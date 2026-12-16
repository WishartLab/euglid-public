"""Assembly-metadata backfill pipeline.

A reference build now records, from the two NCBI reports it fetches anyway,
the assembly and annotation metadata (`assembly_stats`, `assembly_info`,
`annotation_info`, `annotation_release` on the genome) and each contig's
display name, UCSC name, GenBank accession, role, assembly unit and molecule
type (on `chromosomes`). Genomes built before that have none of it. This pass
re-reads the same two reports for one genome and returns the records inline
for Rails to persist — no package download, nothing under `data/genomes/`.

The parsers live in `services/assembly_metadata.py` and are shared with the
build, so a backfilled genome and a freshly built one carry the same fields.
"""
from __future__ import annotations

import logging

from clients import rails_client
from schemas import AssemblyMetadataRequest, AssemblyMetadataResult
from services.assembly_metadata import (
    assembly_metadata_from_report,
    normalize_sequence_rows,
)
from tools.NCBIDatasets import fetch_sequence_report, getGenomeSummaryFromNCBI
from services.reference_integrity import sequence_manifest

logger = logging.getLogger(__name__)


def _progress(job_id: str, progress: int, step: str, *, report: bool) -> None:
    logger.info("[%s] %d%% %s", job_id, progress, step)
    if job_id and report:
        rails_client.update_progress(job_id, progress, step)


def _first_report(accession: str) -> dict | None:
    """The assembly report for `accession`, or None when NCBI has none."""
    summary = getGenomeSummaryFromNCBI(accession) or {}
    reports = summary.get("reports") or []
    return reports[0] if reports else None


def run(req: AssemblyMetadataRequest) -> AssemblyMetadataResult:
    job_id = req.job_id
    accession = req.accession
    report = req.report_progress

    try:
        _progress(job_id, 10, "Fetching NCBI assembly report", report=report)
        source = accession
        assembly_report = _first_report(accession)
        if assembly_report is None and req.paired_accession:
            logger.info("[%s] no assembly report for %s, trying paired %s",
                        job_id, accession, req.paired_accession)
            source = req.paired_accession
            assembly_report = _first_report(source)
        if assembly_report is None:
            return AssemblyMetadataResult(
                job_id=job_id, success=False, accession=accession,
                error=f"NCBI has no assembly report for {accession}"
                      + (f" or {req.paired_accession}" if req.paired_accession else ""),
            )

        genome = assembly_metadata_from_report(assembly_report)
        organism = assembly_report.get("organism") or {}
        if organism.get("organism_name"):
            genome.update(species=organism["organism_name"], genome_name=organism["organism_name"],
                          common_name=organism.get("common_name"))
        counts = ((assembly_report.get("annotation_info") or {}).get("stats") or {}).get("gene_counts") or {}
        for source_key, column in {"total": "genes", "protein_coding": "protein_coding", "non_coding": "non_coding",
                                   "pseudogene": "pseudogene", "other": "other_genes"}.items():
            if counts.get(source_key) is not None:
                genome[column] = int(counts[source_key])
        for source_key, column in {"total_sequence_length": "sequence_length", "total_number_of_chromosomes": "chromosome_count"}.items():
            if source_key in genome["assembly_stats"]:
                genome[column] = genome["assembly_stats"][source_key]

        _progress(job_id, 50, "Fetching NCBI sequence report", report=report)
        sequence_rows = fetch_sequence_report(source)
        rows = normalize_sequence_rows(sequence_rows)
        genome["assembly_info"]["reference_sequences"] = sequence_manifest(sequence_rows, source)

        requested = set(req.chromosome_accessions or [])
        if requested:
            matched = [
                r for r in rows
                if r.get("chr_accession") in requested or r.get("genbank_accession") in requested
            ]
            seen = {r.get("chr_accession") for r in matched} | {r.get("genbank_accession") for r in matched}
            unmatched = sorted(a for a in requested if a not in seen)
        else:
            matched = rows
            unmatched = []

        stats = {
            "report_rows": len(rows),
            "matched": len(matched),
            "unmatched_requested": len(unmatched),
            # Bounded sample so a scaffold-heavy assembly can't flood the log.
            "unmatched_sample": unmatched[:20],
        }
        logger.info("[%s] %s assembly metadata: release=%r contigs matched=%d/%d",
                    job_id, accession, genome.get("annotation_release"),
                    len(matched), len(requested) if requested else len(rows))

        _progress(job_id, 90, "Assembly metadata ready", report=report)
        return AssemblyMetadataResult(
            job_id=job_id, success=True, accession=accession,
            source_accession=source, genome=genome, chromosomes=matched, stats=stats,
        )
    except Exception as exc:
        logger.exception("Assembly-metadata pass failed for %s", accession)
        return AssemblyMetadataResult(
            job_id=job_id, success=False, accession=accession,
            error=f"{type(exc).__name__}: {exc}",
        )
