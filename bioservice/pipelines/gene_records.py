"""Gene records: rebuild a genome's gene rows from its own annotation.

One pass per genome, shared by the reference build and the
`rake genomes:refresh_annotation` backfill:

  MANE summary   -> GRCh38 only: each gene's MANE Select, taken as its
                    representative ahead of the GFF3's tags (tools/MANEService.py)
  GFF3 walk      -> transcripts.jsonl (every transcript) and one locus per gene
  rna.fna, protein.faa
                 -> the representative transcript's mRNA and protein
  NCBI gene reports, UniProtKB (taxon), UniParc InterPro matches, InterPro2GO
                 -> function, GO, domains (services/gene_records.py)
                 -> genes.jsonl, one record per locus with a GeneID
  rewrite_cgview -> the map's gene features, rebuilt from the same records

External sources are required, not best effort: a genome whose UniProt or
UniParc fetch failed would otherwise be written with function silently
missing, and the backfill would count it done. It fails, and a re-run retries.
"""
from __future__ import annotations

import json
import logging
import shutil
import uuid
from pathlib import Path
from typing import Callable

from Bio import SeqIO

from clients import rails_client
from config import settings
from schemas import GeneRecordsRequest, GeneRecordsResult
from services.FileStorage import get_genome_data_dir, load_cgview_json, save_cgview_json
from services.GFF3GeneStructures import ParseStats
from services.cgview_gene_features import feature_for_record, replace_gene_features
from services.gene_records import GeneRecordBuilder, UniProtIndex, iter_gene_records, walk_annotation
from tools import MANEService
from tools.NCBIDatasets import downloadAnnotationFiles, fetch_gene_reports, fetch_sequence_report
from tools.UniParcService import fetch_refseq_matches, load_interpro2go
from tools.UniProtService import fetch_taxon_entries, get_organism_taxonomy_id

logger = logging.getLogger(__name__)

INTERPRO_CACHE = "cache/interpro"
MANE_CACHE = "cache/mane"


def _assembled_seqids(accession: str) -> list[str]:
    return [
        row["refseq_accession"]
        for row in fetch_sequence_report(accession)
        if row.get("role") == "assembled-molecule" and row.get("refseq_accession")
    ]


def build_gene_artifacts(accession: str, files: dict, *, out_dir: Path, work_dir: Path,
                         valid_seqids: list[str] | None, organism_id: int | None,
                         progress: Callable[[int, str], None] = lambda pct, step: None) -> dict:
    """Write genes.jsonl and transcripts.jsonl from annotation files on disk.

    `files` is `{"gff", "rna", "protein"}` (the FASTA may be None). Returns the
    artifact paths and counts, the map features built from the records, the
    counts worth logging, and the source versions.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    genes_path = out_dir / "genes.jsonl"
    transcripts_path = out_dir / "transcripts.jsonl"

    sources: dict = {}
    preferred = None
    if MANEService.applies_to(accession):
        progress(8, "Reading the MANE release summary")
        preferred, mane_meta = MANEService.load_mane_select(Path(settings.work_dir) / MANE_CACHE)
        sources.update(mane_meta)

    progress(10, "Parsing GFF3 feature graph")
    parse_stats = ParseStats()
    transcripts_written = 0
    with open(transcripts_path, "w", encoding="utf-8") as handle:
        def sink(record: dict) -> None:
            nonlocal transcripts_written
            handle.write(json.dumps(record, ensure_ascii=False))
            handle.write("\n")
            transcripts_written += 1

        loci, gene_proteins = walk_annotation(files["gff"], valid_seqids=valid_seqids or None,
                                              transcript_sink=sink, stats=parse_stats,
                                              preferred_transcripts=preferred)
    if not loci:
        raise ValueError(
            f"GFF3 for {accession} yielded no gene loci; the annotation may be empty, "
            "or every seqid was filtered out by the contig list"
        )

    gene_ids = [locus["ncbi_gene_id"] for locus in loci if locus.get("ncbi_gene_id")]
    coding = sum(1 for locus in loci if locus.get("biotype_family") == "PROTEIN_CODING")
    sources["gene_loci"] = len(loci)

    progress(25, f"Fetching NCBI gene reports ({len(gene_ids):,} genes)")
    reports = fetch_gene_reports(gene_ids, str(work_dir / "gene_reports")) if gene_ids else {}
    sources["ncbi_gene_reports"] = len(reports)
    # The records carry the reports' link-out IDs (report_xrefs); Rails marks
    # the genome so genomes:gene_xrefs has nothing left to add to it.
    sources["report_xrefs"] = True

    uniprot = None
    uniparc: dict = {}
    if organism_id:
        progress(40, "Fetching UniProtKB entries for the taxon")
        entries, uniprot_meta = fetch_taxon_entries(organism_id, coding)
        uniprot = UniProtIndex(entries)
        sources.update(uniprot_meta)

        progress(55, "Fetching InterPro matches for the RefSeq proteins (UniParc)")
        uniparc, uniparc_meta = fetch_refseq_matches(organism_id)
        sources.update(uniparc_meta)
    else:
        logger.warning("%s: no taxonomy id, so no UniProt or InterPro enrichment", accession)
        sources["organism_id"] = None

    interpro2go, i2g_meta = load_interpro2go(Path(settings.work_dir) / INTERPRO_CACHE)
    sources.update(i2g_meta)

    progress(70, "Building gene records")
    builder = GeneRecordBuilder(
        rna=SeqIO.index(files["rna"], "fasta") if files.get("rna") else None,
        protein=SeqIO.index(files["protein"], "fasta") if files.get("protein") else None,
        gene_reports=reports, uniprot=uniprot, uniparc=uniparc, interpro2go=interpro2go,
    )
    features: list[dict] = []
    genes_written = 0
    with open(genes_path, "w", encoding="utf-8") as handle:
        for record in iter_gene_records(loci, gene_proteins, builder):
            handle.write(json.dumps(record, ensure_ascii=False))
            handle.write("\n")
            genes_written += 1
            feature = feature_for_record(record)
            if feature is not None:
                features.append(feature)

    stats = {**parse_stats.as_dict(), **dict(sorted(builder.stats.items()))}
    return {
        "genes_jsonl": str(genes_path),
        "genes_written": genes_written,
        "transcripts_jsonl": str(transcripts_path),
        "transcripts_written": transcripts_written,
        "features": features,
        "stats": stats,
        "sources": sources,
    }


def run(req: GeneRecordsRequest) -> GeneRecordsResult:
    accession = req.accession
    work_dir = Path(settings.work_dir) / "gene_records" / f"{accession}-{uuid.uuid4().hex[:8]}"
    out_dir = Path(get_genome_data_dir(accession, req.taxonomy))
    written: list[Path] = []

    def progress(pct: int, step: str) -> None:
        logger.info("[%s] %s %d%% %s", req.job_id, accession, pct, step)
        if req.job_id and req.report_progress:
            rails_client.update_progress(req.job_id, pct, step)

    try:
        progress(5, "Downloading GFF3, RNA and protein FASTA")
        try:
            files = downloadAnnotationFiles(accession, str(work_dir))
        except FileNotFoundError as exc:
            return GeneRecordsResult(job_id=req.job_id, success=False, accession=accession, error=str(exc))

        organism_id = req.organism_id or get_organism_taxonomy_id(accession)
        valid_seqids = req.chromosome_accessions or _assembled_seqids(accession)
        artifacts = build_gene_artifacts(
            accession, files, out_dir=out_dir, work_dir=work_dir,
            valid_seqids=valid_seqids, organism_id=organism_id, progress=progress,
        )
        written = [Path(artifacts["genes_jsonl"]), Path(artifacts["transcripts_jsonl"])]

        cgview_summary: dict = {}
        if req.rewrite_cgview:
            progress(90, "Rebuilding the map's gene features")
            cgview = load_cgview_json(accession, is_example=False)
            if not cgview:
                raise FileNotFoundError(
                    f"no cgview.json.gz on disk for {accession}; build the genome before rewriting its map"
                )
            cgview_summary = replace_gene_features(cgview, artifacts["features"])
            cgview_summary["cgview_json_path"] = save_cgview_json(accession, cgview, taxonomy=req.taxonomy)

        stats = artifacts["stats"]
        logger.info("[%s] %s gene records: %s", req.job_id, accession,
                    json.dumps({"genes": artifacts["genes_written"], **stats, **artifacts["sources"]}))
        return GeneRecordsResult(
            job_id=req.job_id, success=True, accession=accession,
            genes_jsonl=artifacts["genes_jsonl"], genes_written=artifacts["genes_written"],
            transcripts_jsonl=artifacts["transcripts_jsonl"],
            transcripts_written=artifacts["transcripts_written"],
            cgview=cgview_summary, stats=stats,
            sources={**artifacts["sources"], "organism_id": organism_id},
        )
    except Exception as exc:
        logger.exception("Gene-record pass failed for %s", accession)
        for path in written or [out_dir / "genes.jsonl", out_dir / "transcripts.jsonl"]:
            Path(path).unlink(missing_ok=True)
        return GeneRecordsResult(job_id=req.job_id, success=False, accession=accession,
                                 error=f"{type(exc).__name__}: {exc}")
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
