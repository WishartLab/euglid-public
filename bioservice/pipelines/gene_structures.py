"""Gene-structure enrichment pipeline.

Adds exon/intron structure to a reference genome that is already built. The
reference build (`pipelines/reference_genome.py`) mines the GFF3 for gene IDs
and then discards it, so genes in Postgres carry a single start/stop with no
transcript model. This pass re-downloads *only* the GFF3, walks the feature
graph, and writes one NDJSON record per transcript for Rails to ingest into the
`transcripts` table.

Deliberately narrow:
  * Nothing new is retained under `data/genomes/` — the GFF3 goes to a scratch
    dir and is deleted when the pass ends, and `transcripts.jsonl` is deleted by
    `TranscriptArtifactIngester` after it loads.
  * Exon detail is NOT written into `cgview.json.gz`. It reaches the viewer on
    demand through `GET /api/genomes/:accession/gene_structures`, because
    embedding ~1.6M human exon locations in the monolithic CGView JSON would
    roughly double a payload the browser already parses in one shot.
  * No gene rows and no map: this pass only adds structure to genes that are
    already there. Gene rows, and the map's gene layer, are rebuilt per locus
    by the gene-record pass (pipelines/gene_records.py), which also writes
    transcripts.
"""
from __future__ import annotations

import json
import logging
import shutil
import uuid
from pathlib import Path

from clients import rails_client
from config import settings
from schemas import GeneStructureRequest, GeneStructureResult
from services.FileStorage import get_genome_data_dir
from services.GFF3GeneStructures import ParseStats, iter_gene_structures
from pipelines.gene_records import MANE_CACHE
from tools import MANEService
from tools.NCBIDatasets import downloadGff3Only, fetch_sequence_report

logger = logging.getLogger(__name__)


def _progress(job_id: str, progress: int, step: str, *, report: bool = True) -> None:
    logger.info("[%s] %d%% %s", job_id, progress, step)
    if job_id and report:
        rails_client.update_progress(job_id, progress, step)


def _assembled_seqids(accession: str) -> list[str]:
    """Fall back to the NCBI sequence report for assembled-molecule accessions.

    Used only when Rails didn't supply its persisted contig list. Mirrors
    `DatasetService.getChromosomeData`'s `role == "assembled-molecule"` filter.
    """
    try:
        return [
            r["refseq_accession"]
            for r in fetch_sequence_report(accession)
            if r.get("role") == "assembled-molecule" and r.get("refseq_accession")
        ]
    except Exception as exc:
        logger.warning("Sequence report lookup failed for %s: %s", accession, exc)
        return []


def run(req: GeneStructureRequest) -> GeneStructureResult:
    job_id = req.job_id
    accession = req.accession
    report = req.report_progress

    work_dir = Path(settings.work_dir) / "gene_structures" / f"{accession}-{uuid.uuid4().hex[:8]}"
    out_dir = Path(get_genome_data_dir(accession, req.taxonomy))
    out_path = out_dir / "transcripts.jsonl"

    try:
        out_dir.mkdir(parents=True, exist_ok=True)

        _progress(job_id, 5, "Downloading GFF3 annotation", report=report)
        try:
            gff_path = downloadGff3Only(accession, str(work_dir))
        except FileNotFoundError as exc:
            # No annotation for this assembly (common for GenBank-only
            # assemblies). An explicit failure, not an empty success.
            return GeneStructureResult(
                job_id=job_id, success=False, accession=accession,
                error=str(exc),
            )

        valid_seqids = req.chromosome_accessions or _assembled_seqids(accession)
        if not valid_seqids:
            logger.warning(
                "No contig filter available for %s — every GFF3 seqid will be kept",
                accession,
            )

        _progress(job_id, 25, "Parsing GFF3 feature graph", report=report)

        def line_progress(line_no: int) -> None:
            _progress(job_id, 30, f"Parsing GFF3 ({line_no:,} lines)", report=report)

        # The same representative the gene-record pass takes: for GRCh38, MANE
        # Select from MANE's own summary ahead of the GFF3's tags.
        preferred = None
        if MANEService.applies_to(accession):
            preferred, _ = MANEService.load_mane_select(Path(settings.work_dir) / MANE_CACHE)

        written = 0
        # Owned here, not read off the yielded tuple: the zero-transcript branch
        # below needs the counts to explain itself, and no record is yielded in
        # that case.
        stats = ParseStats()
        with open(out_path, "w", encoding="utf-8") as handle:
            for record, _ in iter_gene_structures(
                gff_path,
                valid_seqids=valid_seqids or None,
                progress_cb=line_progress,
                stats=stats,
                preferred_transcripts=preferred,
            ):
                handle.write(json.dumps(record, ensure_ascii=False))
                handle.write("\n")
                written += 1
                if written % 50_000 == 0:
                    _progress(job_id, 60, f"Writing transcripts ({written:,})", report=report)

        if written == 0:
            out_path.unlink(missing_ok=True)
            return GeneStructureResult(
                job_id=job_id, success=False, accession=accession,
                error=(
                    f"GFF3 for {accession} yielded no transcripts. The annotation "
                    "may be empty, or every seqid was filtered out by the contig "
                    "list."
                ),
                stats=stats.as_dict(),
            )

        stats_dict = stats.as_dict()
        logger.info(
            "[%s] %s gene structures: %d transcripts written — %s",
            job_id, accession, written, json.dumps(stats_dict),
        )

        _progress(job_id, 70, f"Parsed {written:,} transcripts", report=report)

        return GeneStructureResult(
            job_id=job_id,
            success=True,
            accession=accession,
            transcripts_jsonl=str(out_path),
            transcripts_written=written,
            stats=stats_dict,
        )
    except Exception as exc:
        logger.exception("Gene-structure pass failed for %s", accession)
        out_path.unlink(missing_ok=True)
        return GeneStructureResult(
            job_id=job_id, success=False, accession=accession,
            error=f"{type(exc).__name__}: {exc}",
        )
    finally:
        # The GFF3 is a transient input; never leave it behind.
        shutil.rmtree(work_dir, ignore_errors=True)
