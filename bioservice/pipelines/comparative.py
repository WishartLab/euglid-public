"""Comparative two-genome alignment pipeline.

Runs synchronously inside the FastAPI request (no RQ — Rails Sidekiq owns
the job-state side via the existing `BioServiceClient` pattern). All this
module guarantees is:

  * submission comparisons keep their final JSON and temporary workspace in
    the owning `data/uploads/<job_id>/` directory; the workspace is removed
    before the request returns,
  * the legacy reference-pair entry point still isolates its build under
    `data/comparative_jobs/` before promoting JSON into its pair cache,
  * the final JSON is written atomically with sidecar metadata,
  * temporary working directories are cleaned up unless `debug_keep_intermediates`.

The canonical-pair short-circuit lives in `lookup_cached()` so callers can
ask "is this already built?" without invoking the rest of the pipeline.
"""
from __future__ import annotations

import json
import logging
import os
import platform
import shutil
import subprocess
import sys
import time
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from clients import rails_client
from config import settings
from services.ComparativeJson import (
    DEFAULT_PIPELINE_PARAMETERS,
    atomic_write_json,
    build_alignments,
    build_comparative_json,
    build_lod,
    cache_key_for,
    canonicalize_pair,
    validate_accession,
    validate_payload,
)
from tools.minimap2 import (
    have_minimap2,
    minimap2_version,
    parse_paf_file,
    run_minimap2,
)
from tools.minimap2_windows import OVERLAP_BP, WINDOW_BP, run_minimap2_windowed
from tools.fasta import open_fasta_text
from services.run_receipt import RunReceipt, read_optional, sha256_file
from services.assembly_scan import cached_reference_scan, fingerprint, scan_assembly
from services.assembly_report import (
    REPORT_FILES, REPORT_FORMAT, alignment_metrics, fill_completeness, region_readers, report_files,
    scope_section, single_sequence_scope, unaligned_rows, write_report,
)
from services.assembly_differences import DIFFERENCE_POLICY, find_differences
from services.assembly_metadata import is_organelle
from services.submission_map import build_map, combine_readers, gc_readers, write_map
from services.assembly_completeness import COMPLETENESS_POLICY, CompletenessRun
from services.assembly_contamination import CONTAMINATION_POLICY, ContaminationScreen
from services.gene_order import gene_order_section
from pipelines.refusals import NO_ALIGNMENTS, UploadRefused
from services import upload_copies

from tools.miniprot import (
    have_miniprot,
    miniprot_version,
    parse_miniprot_gff,
    start_miniprot,
)
from services.submission_genes import (
    POLICY,
    assess_cds,
    load_genes,
    project_genes,
)
from services.submission_proteins import (
    LOCUS_POLICY,
    PROTEIN_POLICY,
    evidence_counts,
    index_genes,
    merge_evidence,
    one_gene_per_locus,
    place_proteins,
    protein_sets,
)
from tools.NCBIDatasets import downloadGenomeDataset, fetchChromosomeAccessionMap

logger = logging.getLogger(__name__)


# Legacy standalone reference-pair cache paths. Submission comparisons never
# read or create either directory; their artifacts are scoped to the owning
# upload/job directory instead. Keep these definitions only while the old
# internal `run()` entry point remains available.
COMPARATIVE_JSON_DIR = Path(
    os.getenv("COMPARATIVE_JSON_DIR")
    or (settings.data_dir / "comparative_json")
)
COMPARATIVE_JOBS_DIR = Path(
    os.getenv("COMPARATIVE_JOBS_DIR")
    or (settings.data_dir / "comparative_jobs")
)


@dataclass
class CachedResult:
    """Information returned by `lookup_cached()` when a hit exists."""
    cache_key: str
    json_path: Path
    metadata_path: Path
    canonical: tuple[str, str]


@dataclass
class PipelineResult:
    """End state of a comparative job. The orchestrator hands this back to the
    FastAPI handler, which projects it into the HTTP response."""
    cache_key: str
    json_path: Path
    metadata_path: Path
    canonical: tuple[str, str]
    requested: tuple[str, str]
    cached: bool
    alignment_count: int
    duration_seconds: float


def cache_paths(cache_key: str) -> tuple[Path, Path]:
    """Return the (json, metadata) paths for a given cache key. Files may not
    exist yet — this is pure path arithmetic."""
    base = COMPARATIVE_JSON_DIR / f"{cache_key}.json"
    meta = COMPARATIVE_JSON_DIR / f"{cache_key}.metadata.json"
    return base, meta


def lookup_cached(
    target_accession: str,
    query_accession: str,
    *,
    allow_self_compare: bool = False,
) -> Optional[CachedResult]:
    """Return the cached result for `(target, query)` if present, else None.

    Validates and canonicalises the pair, so callers can call this on raw
    user input. Raises `ValueError` for malformed accessions — same contract
    as `run()` so the FastAPI handler can deal with both in one place.
    """
    canon = canonicalize_pair(target_accession, query_accession,
                              allow_self_compare=allow_self_compare)
    key = cache_key_for(*canon)
    json_path, meta_path = cache_paths(key)
    if (
        json_path.exists()
        and json_path.stat().st_size > 0
        and meta_path.exists()
        and meta_path.stat().st_size > 0
    ):
        return CachedResult(
            cache_key=key,
            json_path=json_path,
            metadata_path=meta_path,
            canonical=canon,
        )
    return None


def _progress(
    job_id: str | None,
    pct: int,
    step: str,
    *,
    reference_details: dict | None = None,
) -> None:
    logger.info("[%s] %d%% %s", job_id or "comparative", pct, step)
    if job_id:
        try:
            rails_client.update_progress(
                job_id, pct, step, reference_details=reference_details,
            )
        except Exception as exc:
            # Progress is best-effort. Don't fail the job because Rails
            # transiently isn't listening — the final HTTP response still
            # carries the result.
            logger.debug("progress callback dropped (%s): %s", job_id, exc)


_NON_GENOME_FASTA_FILENAMES = frozenset({
    # `datasets download genome --include rna,cds,protein` plops these next
    # to the actual chromosome FASTAs. Concatenating them produces a
    # "genome" with tens of thousands of tiny "chromosomes" that are
    # actually individual RNAs / CDSes and minimap2 with -x asm10 yields
    # zero hits.
    "rna.fna",
    "cds.fna",
    "cds_from_genomic.fna",
    "rna_from_genomic.fna",
    "protein.faa",
    "pep.faa",
})


def _is_genome_fasta(p: Path) -> bool:
    """True iff this FASTA is a whole-genome / per-chromosome assembly file,
    not a transcript/CDS/protein export. See `_NON_GENOME_FASTA_FILENAMES`.
    """
    if not p.is_file():
        return False
    name = p.name.lower()
    if name in _NON_GENOME_FASTA_FILENAMES:
        return False
    if name.endswith(".faa"):
        return False
    # Belt-and-suspenders substring check in case NCBI ever renames the
    # transcript/CDS exports (`*_from_genomic.fna` variants, accession-
    # prefixed CDS files).
    bad_substrings = ("cds_from_genomic", "rna_from_genomic", "protein", "_cds.", "_rna.")
    return not any(s in name for s in bad_substrings)


def _locate_assembly_fasta(work_dir: Path, accession: str) -> Path:
    """Find or build a single FASTA of the assembly's chromosomes.

    The NCBI datasets layout is `<work_dir>/ncbi_dataset/data/<accession>/`
    and contains one or more FASTAs. We prefer the combined
    `<accession>_<assembly>_genomic.fna` when present, otherwise concatenate
    per-chromosome FASTAs into a single file for minimap2. In either case we
    refuse CDS / RNA / protein exports so the comparative pipeline aligns
    chromosomes against chromosomes, not coding sequences against coding
    sequences.
    """
    asm_dir = work_dir / "ncbi_dataset" / "data" / accession
    if not asm_dir.exists():
        raise FileNotFoundError(f"Assembly directory not found after download: {asm_dir}")

    combined_candidates = [
        p for p in sorted(asm_dir.glob("*_genomic.fna")) if _is_genome_fasta(p)
    ]
    if combined_candidates:
        return combined_candidates[0]

    # Per-chromosome FASTAs — concatenate them into a single file inside the
    # work_dir so minimap2 can index in one pass. Skip CDS / RNA / protein
    # exports here too.
    chr_fastas = [
        p for p in sorted(asm_dir.glob("*.fna")) + sorted(asm_dir.glob("*.fa"))
        if _is_genome_fasta(p)
    ]
    if not chr_fastas:
        raise FileNotFoundError(
            f"No genome FASTA files found under {asm_dir} "
            f"(refusing CDS / RNA / protein exports)"
        )

    combined = work_dir / f"{accession}.combined.fna"
    with combined.open("w", encoding="utf-8") as out:
        for p in chr_fastas:
            with p.open("r", encoding="utf-8") as fh:
                shutil.copyfileobj(fh, out)
    return combined


def _read_fasta_lengths(fasta_path: Path, check_deadline=lambda: None) -> dict[str, int]:
    """Parse a FASTA's sequence-length table without holding the bases in RAM.

    Reads the file line by line and accumulates counts per `>name` header.
    Strips out anything after the first whitespace in the header so the
    chromosome names line up with what minimap2 emits in PAF column 1/6.
    """
    lengths: dict[str, int] = {}
    current: str | None = None
    if not fasta_path.exists():
        raise FileNotFoundError(fasta_path)
    # Content sniffing is essential here: older Rails uploads kept gzip bytes
    # under the canonical extensionless-compression name `genome.fasta`.
    with open_fasta_text(fasta_path) as fh:
        for index, line in enumerate(fh):
            if index % 4096 == 0:
                check_deadline()
            if line.startswith(">"):
                parts = line[1:].strip().split()
                if not parts or parts[0] in lengths:
                    raise ValueError("FASTA has an empty or duplicate sequence identifier")
                current = parts[0]
                lengths[current] = 0
            elif line.strip():
                if current is None or set(line.strip().upper()) - set("ACGTRYSWKMBDHVN"):
                    raise ValueError("FASTA contains invalid nucleotide sequence or data before its header")
                lengths[current] += len(line.strip())
    if not lengths or any(length == 0 for length in lengths.values()):
        raise ValueError(f"FASTA contains no sequences: {fasta_path}")
    return lengths


def _read_fai_lengths(fai_path: Path) -> dict[str, int]:
    """Contig lengths from a samtools `.fai` (name, length, offset, ...)."""
    lengths: dict[str, int] = {}
    with Path(fai_path).open("r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 or not parts[0] or parts[0] in lengths:
                raise ValueError(f"Malformed or duplicate entry in FASTA index: {fai_path}")
            try:
                length = int(parts[1])
            except ValueError as exc:
                raise ValueError(f"Malformed length in FASTA index: {fai_path}") from exc
            if length <= 0:
                raise ValueError(f"Empty contig in FASTA index: {fai_path}")
            lengths[parts[0]] = length
    if not lengths:
        raise ValueError(f"FASTA index lists no contigs: {fai_path}")
    return lengths


def _fetch_assembly_metadata(accession: str) -> dict:
    """Pull display-name fields from `datasets summary genome accession <X>`.

    Falls back to a bare-bones dict on failure — the comparative pipeline
    doesn't need full taxonomy enrichment, just enough to label the rings.
    """
    try:
        from tools.NCBIDatasets import getGenomeSummaryFromNCBI
        summary = getGenomeSummaryFromNCBI(accession)
    except Exception as exc:
        logger.warning("summary fetch failed for %s, falling back to id-only: %s",
                       accession, exc)
        return {"id": accession, "name": accession}
    reports = summary.get("reports") or []
    if not reports:
        return {"id": accession, "name": accession}
    rpt = reports[0]
    org  = rpt.get("organism") or {}
    asm  = rpt.get("assembly_info") or {}
    return {
        "id": accession,
        "name": asm.get("assembly_name") or accession,
        "taxon": org.get("organism_name") or None,
    }


def _prepare_side(
    accession: str,
    work_dir: Path,
    *,
    local_fasta: str | Path | None = None,
    local_label: str | None = None,
    local_fai: str | Path | None = None,
    validated_lengths: dict | None = None,
    check_deadline=lambda: None,
) -> tuple[Path, dict[str, int], dict[str, str], dict]:
    """Return ``(fasta, lengths, name_map, metadata)`` for one side of a comparison.

    **NCBI side** (``local_fasta`` is None): download the assembly, locate its
    genome FASTA, and fetch the summary + assembled-molecule chromosome-name map.

    **Local side** (``local_fasta`` given): use that FASTA directly — no NCBI. The
    chromosome-name map is the *identity* over its contig ids (so
    ``_build_chromosome_block`` keeps every contig and ``_rename_alignment_block``
    renames each to itself), and metadata is a minimal locally-built dict labeled
    ``local_label``. This is how an uploaded genome joins a comparison without a
    valid GCA/GCF accession.
    """
    if local_fasta is not None:
        fasta = Path(local_fasta)
        if not fasta.exists():
            raise FileNotFoundError(f"upload FASTA not found: {fasta}")
        # A prebuilt reference index gives the lengths without streaming the
        # (validated, trusted) reference again; uploads are always parsed.
        lengths = (_read_fai_lengths(Path(local_fai)) if local_fai else
                   validated_lengths if validated_lengths is not None else _read_fasta_lengths(fasta, check_deadline))
        name_map = {contig: contig for contig in lengths}  # identity: keep + no-rename
        label = local_label or fasta.stem
        meta = {"id": label, "name": fasta.stem, "taxon": "Uploaded genome"}
        return fasta, lengths, name_map, meta

    downloadGenomeDataset(accession, str(work_dir))
    fasta = _locate_assembly_fasta(work_dir, accession)
    lengths = _read_fasta_lengths(fasta, check_deadline)
    name_map = fetchChromosomeAccessionMap(accession)
    meta = _fetch_assembly_metadata(accession)
    return fasta, lengths, name_map, meta


def _datasets_version() -> str | None:
    try:
        out = subprocess.run(
            ["datasets", "--version"], capture_output=True, text=True, timeout=10,
        )
        if out.returncode == 0:
            return (out.stdout or "").strip() or None
    except (OSError, subprocess.SubprocessError):
        pass
    return None


_SEX_CHROMOSOME_ORDER = {"X": 0, "Y": 1, "Z": 2, "W": 3}
_ORGANELLE_NAMES = {"MT", "MITO", "M", "PLTD", "PT", "CP", "CHLORO"}


def _chromosome_sort_key(chrom_name: str) -> tuple:
    """Order chromosomes: autosomes ascending → sex (X, Y, Z, W) → MT/organelle.

    Used to lay rings out so a viewer reads "1, 2, …, 22, X, Y, MT" instead
    of the FASTA's natural (lexicographic) order. Anything that doesn't
    look like a number or a known sex/organelle label sorts last,
    alphabetically, so unusual labels still round-trip predictably.
    """
    upper = chrom_name.upper()
    if chrom_name.isdigit():
        return (0, int(chrom_name), "")
    if upper in _SEX_CHROMOSOME_ORDER:
        return (1, _SEX_CHROMOSOME_ORDER[upper], upper)
    if upper in _ORGANELLE_NAMES:
        return (2, 0, upper)
    return (3, 0, upper)


def _build_chromosome_block(
    fasta_lengths: dict[str, int],
    accession_to_name: dict[str, str],
) -> list[dict]:
    """Project FASTA lengths into the public `chromosomes[]` shape.

    `accession_to_name` is the NCBI assembled-molecule map — anything in
    `fasta_lengths` that isn't in it is dropped (unplaced scaffolds, patches,
    alt-loci). The emitted `name` is the biological chromosome label (e.g.
    "1", "X", "MT") and the FASTA-side accession is preserved as `accession`.
    Output is sorted via `_chromosome_sort_key`.
    """
    out = [
        {
            "name": accession_to_name[acc],
            "length": int(length),
            "accession": acc,
        }
        for acc, length in fasta_lengths.items()
        if acc in accession_to_name
    ]
    out.sort(key=lambda c: _chromosome_sort_key(c["name"]))
    return out


def _rename_alignment_block(
    block: dict,
    target_map: dict[str, str],
    query_map: dict[str, str],
) -> dict | None:
    """Rewrite an alignment / LOD block's `target.chr` and `query.chr` from
    refseq accessions to the matching NCBI chr_name. Returns `None` when
    either side references a chromosome we're not exposing (so the caller can
    drop it).
    """
    t_acc = block.get("target", {}).get("chr")
    q_acc = block.get("query", {}).get("chr")
    if t_acc not in target_map or q_acc not in query_map:
        return None
    return {
        **block,
        "target": {**block["target"], "chr": target_map[t_acc]},
        "query":  {**block["query"],  "chr": query_map[q_acc]},
    }


def _rename_lod(
    lod: list[dict],
    target_map: dict[str, str],
    query_map: dict[str, str],
) -> list[dict]:
    renamed: list[dict] = []
    for level in lod:
        kept = [
            b for b in (
                _rename_alignment_block(b, target_map, query_map)
                for b in (level.get("blocks") or [])
            ) if b is not None
        ]
        if kept:
            renamed.append({"min_length": level["min_length"], "blocks": kept})
    return renamed


def _write_metadata(
    metadata_path: Path,
    *,
    cache_key: str,
    canonical: tuple[str, str],
    requested: tuple[str, str],
    pipeline_parameters: dict,
    target_meta: dict,
    query_meta: dict,
    target_chromosomes: list[dict],
    query_chromosomes: list[dict],
    json_path: Path,
    alignment_count: int,
    lod_summary: list[dict],
) -> None:
    payload = {
        "cache_key": cache_key,
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source_accessions": {
            "canonical": list(canonical),
            "requested": list(requested),
        },
        "pipeline_parameters": pipeline_parameters,
        "input_assemblies": {
            "target": {
                **target_meta,
                "chromosomes": target_chromosomes,
                "total_length": sum(c["length"] for c in target_chromosomes),
            },
            "query": {
                **query_meta,
                "chromosomes": query_chromosomes,
                "total_length": sum(c["length"] for c in query_chromosomes),
            },
        },
        "file_size_bytes": json_path.stat().st_size if json_path.exists() else 0,
        "alignment_count": alignment_count,
        "lod_levels": lod_summary,
        "software_versions": {
            "minimap2": minimap2_version(),
            "miniprot": miniprot_version(),
            "datasets": _datasets_version(),
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
    }
    atomic_write_json(metadata_path, payload)


def run(
    target_accession: str,
    query_accession: str,
    *,
    force_rebuild: bool = False,
    debug_keep_intermediates: bool = False,
    allow_self_compare: bool = False,
    job_id: str | None = None,
    pipeline_parameters: dict | None = None,
) -> PipelineResult:
    """Run the full comparative pipeline end to end.

    On cache hit (and `force_rebuild=False`) returns immediately with
    `cached=True`. Otherwise runs the download/alignment/JSON-build flow
    inside a per-job working directory, atomically promotes the result to
    the public cache, and cleans up unless `debug_keep_intermediates`.
    """
    started = time.monotonic()
    canon = canonicalize_pair(target_accession, query_accession,
                              allow_self_compare=allow_self_compare)
    canon_a, canon_b = canon
    requested = (target_accession.strip().upper(), query_accession.strip().upper())
    cache_key = cache_key_for(canon_a, canon_b)
    json_path, metadata_path = cache_paths(cache_key)
    COMPARATIVE_JSON_DIR.mkdir(parents=True, exist_ok=True)
    COMPARATIVE_JOBS_DIR.mkdir(parents=True, exist_ok=True)

    if (
        not force_rebuild
        and json_path.exists()
        and json_path.stat().st_size > 0
        and metadata_path.exists()
        and metadata_path.stat().st_size > 0
    ):
        _progress(job_id, 100, "Cache hit")
        with json_path.open("r", encoding="utf-8") as fh:
            alignment_count = len(json.load(fh).get("alignments") or [])
        return PipelineResult(
            cache_key=cache_key,
            json_path=json_path,
            metadata_path=metadata_path,
            canonical=canon,
            requested=requested,
            cached=True,
            alignment_count=alignment_count,
            duration_seconds=time.monotonic() - started,
        )

    if not have_minimap2():
        raise RuntimeError(
            "minimap2 binary not found on PATH. "
            "Install it via `conda env update -f environment.yaml` or add to PATH."
        )

    params = {**DEFAULT_PIPELINE_PARAMETERS, **(pipeline_parameters or {})}
    work_dir = COMPARATIVE_JOBS_DIR / f"{cache_key}_{uuid.uuid4().hex[:8]}"
    work_dir.mkdir(parents=True, exist_ok=True)
    target_dir = work_dir / "target"
    query_dir  = work_dir / "query"
    target_dir.mkdir(parents=True, exist_ok=True)
    query_dir.mkdir(parents=True, exist_ok=True)

    try:
        _progress(job_id, 10, f"Preparing {canon_a}")
        target_fasta, target_lengths, target_name_map, target_meta = _prepare_side(canon_a, target_dir)
        _progress(job_id, 45, f"Preparing {canon_b}")
        query_fasta, query_lengths, query_name_map, query_meta = _prepare_side(canon_b, query_dir)

        _progress(job_id, 58, "Building chromosome blocks")
        target_chromosomes = _build_chromosome_block(target_lengths, target_name_map)
        query_chromosomes  = _build_chromosome_block(query_lengths,  query_name_map)

        _progress(job_id, 65, "Running minimap2")
        paf_path = work_dir / "alignment.paf"
        run_minimap2(
            target_fasta=target_fasta,
            query_fasta=query_fasta,
            output_paf=paf_path,
            preset=params.get("preset", "asm10"),
            threads=int(os.getenv("MINIMAP2_THREADS", "4")),
            timeout=int(os.getenv("MINIMAP2_TIMEOUT_SECONDS", str(60 * 60 * 5))),
        )

        _progress(job_id, 80, "Parsing PAF + building alignments[]")
        paf_records = parse_paf_file(paf_path)
        raw_alignments = build_alignments(
            paf_records,
            target_first=True,
            min_length=int(params.get("min_alignment_length_for_json") or 0),
            min_identity=params.get("min_identity_for_json"),
        )
        alignments = [
            a for a in (
                _rename_alignment_block(a, target_name_map, query_name_map)
                for a in raw_alignments
            ) if a is not None
        ]

        _progress(job_id, 88, f"Aggregating LOD ({len(alignments)} alignments)")
        lod = build_lod(alignments)

        _progress(job_id, 92, "Assembling cgview-comparative-v1 JSON")
        payload = build_comparative_json(
            canonical_pair=canon,
            requested_pair=requested,
            target_genome={
                **target_meta,
                "chromosomes": target_chromosomes,
            },
            query_genome={
                **query_meta,
                "chromosomes": query_chromosomes,
            },
            alignments=alignments,
            lod=lod,
            pipeline_parameters=params,
            generator_version=minimap2_version(),
        )

        validate_payload(payload)
        atomic_write_json(json_path, payload)

        _progress(job_id, 97, "Writing metadata sidecar")
        _write_metadata(
            metadata_path,
            cache_key=cache_key,
            canonical=canon,
            requested=requested,
            pipeline_parameters=params,
            target_meta=target_meta,
            query_meta=query_meta,
            target_chromosomes=target_chromosomes,
            query_chromosomes=query_chromosomes,
            json_path=json_path,
            alignment_count=len(alignments),
            lod_summary=[
                {"min_length": lvl["min_length"], "block_count": len(lvl["blocks"])}
                for lvl in lod
            ],
        )

        _progress(job_id, 99, "Cleaning up temporary files")
        if not debug_keep_intermediates:
            shutil.rmtree(work_dir, ignore_errors=True)

        _progress(job_id, 100, f"Done ({len(alignments)} alignments)")
        return PipelineResult(
            cache_key=cache_key,
            json_path=json_path,
            metadata_path=metadata_path,
            canonical=canon,
            requested=requested,
            cached=False,
            alignment_count=len(alignments),
            duration_seconds=time.monotonic() - started,
        )

    except Exception:
        logger.exception("comparative pipeline failed (cache_key=%s)", cache_key)
        # Don't leave a half-built JSON in the public cache. atomic_write_json
        # only renames after a successful write so we shouldn't have one, but
        # belt-and-suspenders in case the failure happened mid-rename.
        for stale in (
            json_path.with_suffix(json_path.suffix + ".tmp"),
            metadata_path.with_suffix(metadata_path.suffix + ".tmp"),
        ):
            try:
                stale.unlink()
            except FileNotFoundError:
                pass
        if not debug_keep_intermediates:
            shutil.rmtree(work_dir, ignore_errors=True)
        raise



def _begin_protein_evidence(
    *,
    reference_proteins_path: str | None,
    upload_fasta: Path,
    work_dir: Path,
    gene_index: dict[int, dict],
):
    """Start miniprot when it can run, and say exactly why when it cannot.

    Returns ``(summary, run)``, the run None when miniprot does not run. A
    missing binary or a reference with no protein sequences is recorded on the
    artifact as an explicit status rather than a silent absence. A tool
    failure raises when the run is collected. Proteins whose genes use another
    genetic code (mitochondrial ones, usually) are aligned under it, after the
    rest.
    """
    summary = {"status": "completed", "reason": None, "policy": PROTEIN_POLICY,
               "miniprot_version": miniprot_version()}
    if not reference_proteins_path:
        return {**summary, "status": "unavailable",
                "reason": "The selected reference stores no protein sequences"}, None
    if not Path(reference_proteins_path).is_file():
        raise FileNotFoundError("Reference protein artifact is missing")
    if not have_miniprot():
        return {**summary, "status": "unavailable",
                "reason": "miniprot is not installed on the bioservice"}, None
    threads = int(os.getenv("MINIPROT_THREADS", os.getenv("MINIMAP2_THREADS", "4")))
    sets = protein_sets(Path(reference_proteins_path), gene_index, work_dir)
    summary["parameters"] = {"gff": True, "threads": threads,
                             "genetic_codes": [{"translation_table": table, "proteins": count}
                                               for table, _fasta, count in sets]}
    return summary, start_miniprot(genome_fasta=upload_fasta, protein_fasta=[(table, fasta) for table, fasta, _ in sets],
                                   output_gff=work_dir / "proteins.gff", threads=threads)


def _artifacts(directory: Path, names) -> dict:
    """Size and SHA-256 of each named file that exists, for the run receipt."""
    return {name: {"bytes": (directory / name).stat().st_size, "sha256": sha256_file(directory / name)}
            for name in names if (directory / name).is_file()}


def _completeness_stage(completeness, receipt, *, reference_fasta, out_dir):
    with receipt.stage("completeness_assessment", lineage=completeness.lineage,
                       threads=COMPLETENESS_POLICY["threads"]) as stage:
        section = completeness.collect(timeout=None, reference_fasta=reference_fasta, out_dir=out_dir)
        stage["concurrent_wall_seconds"] = section.get("wall_seconds")
        if section["status"] != "completed":
            stage.update(outcome=section["status"], reason=section["reason"])
    return section


COMPLETENESS_FILES = ("assembly.report.json", "busco_full_table.tsv", "completeness_upload.log",
                      "completeness_reference.log")


def _finish_completeness(completeness, receipt, *, reference_fasta, out_dir):
    """Wait for compleasm after the results were published, then fill in the
    report's completeness section and the receipt's checksums."""
    section = _completeness_stage(completeness, receipt, reference_fasta=reference_fasta, out_dir=out_dir)
    fill_completeness(out_dir, section)
    receipt.data["artifacts"].update(_artifacts(Path(out_dir), COMPLETENESS_FILES))
    receipt.save()


def _resume_completeness(request: dict) -> None:
    """Run completeness again for a result published before it finished, when
    its worker stopped in between (a restart or a reboot)."""
    directory = Path(request["out_dir"])
    scratch = Path(settings.work_dir) / f"completeness-{request['job_id']}-{uuid.uuid4().hex[:8]}"
    completeness = None
    try:
        upload = upload_copies.local_copy(request["job_id"], request["upload_fasta_path"]) or request["upload_fasta_path"]
        completeness = CompletenessRun.begin(upload, request["reference_fasta_path"], scratch,
                                             settings.data_dir,
                                             taxonomy=(request.get("reference_provenance") or {}).get("taxonomy"))
        _finish_completeness(completeness, RunReceipt.reopen(directory / "run.receipt.json"),
                             reference_fasta=request["reference_fasta_path"], out_dir=directory)
    except Exception as exc:
        logger.exception("Completeness of %s could not be recorded", request["job_id"])
        abandon_completeness(request, f"Completeness could not be recorded: {exc}")
    finally:
        if completeness is not None:
            completeness.stop()
        shutil.rmtree(scratch, ignore_errors=True)


def abandon_completeness(request: dict, reason: str) -> None:
    """Record as failed the completeness of a published result that will not
    finish; its results stand. The comparison queue calls this when the worker
    kept stopping while compleasm ran."""
    directory = Path(request["out_dir"])
    report = read_optional(directory / "assembly.report.json")
    if not report or (report.get("completeness") or {}).get("status") != "running":
        return
    fill_completeness(directory, {**report["completeness"], "status": "failed", "reason": reason})
    receipt = RunReceipt.reopen(directory / "run.receipt.json")
    stage = next(s for s in receipt.data["stages"] if s["name"] == "completeness_assessment")
    stage.update(outcome="failed", reason=reason)
    receipt.data["artifacts"].update(_artifacts(directory, ("assembly.report.json",)))
    receipt.save()


def _run_submission_comparison(
    *,
    reference_accession: str,
    upload_fasta_path: str,
    receipt: RunReceipt,
    publish,
    reference_provenance: dict | None = None,
    job_id: str,
    out_dir: str,
    reference_fasta_path: str | None = None,
    reference_fai_path: str | None = None,
    reference_genes_path: str | None = None,
    reference_proteins_path: str | None = None,
    reference_signature_path: str | None = None,
    force_rebuild: bool = False,
    pipeline_parameters: dict | None = None,
) -> PipelineResult:
    """Align once against local reference data and transfer its annotation.

    Nucleotide track: project supported gene spans (and their CDS) through the
    minimap2 alignment. Protein track: place the reference proteins with
    miniprot, which runs beside minimap2. All durable results live in the
    submission directory. No reference download is needed. A missing local
    reference is an explicit error.

    ``publish(result)`` is called once the results are written. When
    completeness (compleasm, beside the alignment) is still running then, its
    report section is published pending and filled in before this returns.

    No stage has a time limit: a large assembly may take more than an hour,
    and Rails waits for it.
    """
    started = receipt.started

    reference = validate_accession(reference_accession)  # reference IS a real accession
    label = f"user_{job_id}"
    canonical = (reference, label)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    json_path = out_dir / "comparison.json"
    metadata_path = out_dir / "comparison.metadata.json"
    genes_path = out_dir / "genes.json"

    if not have_minimap2():
        raise RuntimeError(
            "minimap2 binary not found on PATH. "
            "Install it via `conda env update -f environment.yaml` or add to PATH."
        )

    metadata_path.unlink(missing_ok=True)  # written last: never cache an incomplete rebuild
    if not reference_fasta_path or not reference_genes_path:
        raise ValueError("Submission annotation requires local reference FASTA and gene artifacts")
    if not Path(reference_genes_path).is_file():
        raise FileNotFoundError("Reference gene artifact is missing")
    if reference_proteins_path and not Path(reference_proteins_path).is_file():
        raise FileNotFoundError("Reference protein artifact is missing")
    params = {**DEFAULT_PIPELINE_PARAMETERS, **(pipeline_parameters or {}),
              "gene_projection": POLICY, "protein_placement": PROTEIN_POLICY, "locus_resolution": LOCUS_POLICY}

    # Submission comparisons are wholly job-scoped. Keep even the temporary
    # PAF beside the owning job rather than creating a global
    # data/comparative_jobs workspace. A retry clears abandoned workspaces from
    # an interrupted prior attempt; `finally` removes the current one.
    for stale_work_dir in out_dir.glob(".comparison-work-*"):
        if stale_work_dir.is_dir():
            shutil.rmtree(stale_work_dir, ignore_errors=True)
    work_dir = out_dir / f".comparison-work-{uuid.uuid4().hex[:8]}"
    work_dir.mkdir(parents=True, exist_ok=True)
    # compleasm writes many small files: its scratch stays on the local disk.
    completeness, completeness_dir = None, Path(settings.work_dir) / f"completeness-{job_id}-{uuid.uuid4().hex[:8]}"
    contamination, contamination_dir = None, Path(settings.work_dir) / f"contamination-{job_id}-{uuid.uuid4().hex[:8]}"
    # Windows of chromosome-scale sequences are a full copy of them: local disk too.
    windows_dir = Path(settings.work_dir) / f"windows-{job_id}-{uuid.uuid4().hex[:8]}"
    proteins = None

    try:
        # Submission matching already consumed the first 60% of the parent Job
        # (scan + sourmash + user choice), so comparison progress must occupy
        # 61–100 rather than making the UI jump backwards to 15%.
        with receipt.stage("comparison_preparation"):
            _progress(job_id, 64, f"Reading local reference {reference}")
            if reference_fai_path and not Path(reference_fai_path).is_file():
                raise FileNotFoundError("Reference FASTA index is missing")
            # A reference never changes in place, so its scan (statistics and
            # checksum) is computed once and reused while the file is unchanged.
            reference_scan, reference_scan_reused = cached_reference_scan(reference_fasta_path)
            target_fasta, target_lengths, target_name_map, _ = _prepare_side(
                reference, work_dir, local_fasta=reference_fasta_path, local_label=reference,
                local_fai=reference_fai_path,
                validated_lengths=reference_scan["contigs"],
            )
            target_meta = {"id": reference, "name": reference}
            organelles = {c["accession"] for c in (reference_provenance or {}).get("reference_contigs") or []
                          if is_organelle(c.get("molecule_type"))}
            genes, total_genes, unplaced_genes = load_genes(Path(reference_genes_path), target_lengths,
                                                            circular=organelles)
            gene_index = index_genes(Path(reference_genes_path))

            target_chromosomes = _build_chromosome_block(target_lengths, target_name_map)
            display_names = {c["accession"]: c["name"]
                             for c in (reference_provenance or {}).get("reference_contigs") or []
                             if c.get("accession") and c.get("name")}
            # The length of the FASTA the upload is aligned against, organelles
            # included, so the status page states the same reference the map
            # draws (the catalogue's summary length can leave organelles out).
            _progress(
                job_id,
                70,
                "Reference genome ready",
                reference_details={
                    # The reference's own names ("VII", "MT") where its catalogue
                    # row records them, so the card can tell a mitochondrion
                    # from an accession; the FASTA name otherwise.
                    "chromosome_names": [display_names.get(c["accession"], c["name"]) for c in target_chromosomes],
                    "sequence_length": sum(target_lengths.values()),
                },
            )

            _progress(job_id, 72, "Reading uploaded genome")
            upload_scan = read_optional(out_dir / "assembly.scan.json")
            manifest_reused = bool(upload_scan and upload_scan.get("format") == "assembly-scan-v1"
                                   and upload_scan.get("fingerprint") == fingerprint(upload_fasta_path))
            if not manifest_reused:
                upload_scan = scan_assembly(upload_fasta_path)
                atomic_write_json(out_dir / "assembly.scan.json", upload_scan)
            # This host's copy of the upload when matching made one; the
            # original is still what identifies the input.
            local_upload = upload_copies.local_copy(job_id, upload_fasta_path)
            query_fasta = local_upload or Path(upload_fasta_path)
            receipt.data["upload_local_copy"] = local_upload is not None
            query_lengths = upload_scan["contigs"]
            # One sequence (a chromosome) is compared with its counterpart; see SINGLE_SEQUENCE_SCOPE.
            single_sequence = len(query_lengths) == 1
            query_name_map = {name: name for name in query_lengths}
            query_meta = {"id": label, "name": label, "taxon": "Uploaded genome"}
            if reference_scan["contigs"] != target_lengths:
                raise ValueError("Reference FASTA index disagrees with reference sequence")
            receipt.data["inputs"] = {"upload": upload_scan["checksum"],
                "reference": reference_scan["checksum"],
                "reference_genes_sha256": sha256_file(reference_genes_path),
                "reference_proteins_sha256": sha256_file(reference_proteins_path) if reference_proteins_path else None}
            receipt.data["reference"] = {"assembly_accession": reference, **(reference_provenance or {})}
            receipt.data["upload_manifest_reused"] = manifest_reused
            receipt.data["reference_scan_reused"] = reference_scan_reused

            query_chromosomes  = _build_chromosome_block(query_lengths,  query_name_map)

        # Completeness runs beside the alignment. When it is still running once
        # everything else is done, the results are published without it.
        if single_sequence:
            completeness = CompletenessRun.skipped("One sequence was uploaded; completeness describes whole assemblies")
        else:
            completeness = CompletenessRun.begin(query_fasta, reference_fasta_path, completeness_dir, settings.data_dir,
                                                 taxonomy=(reference_provenance or {}).get("taxonomy"))
        # So does the contamination screen, which reuses the matching sketch,
        # and miniprot, which places the reference proteins without the
        # nucleotide alignment.
        contamination = ContaminationScreen.begin(query_fasta, contamination_dir, settings.data_dir,
                                                  reference_signature=reference_signature_path)
        protein_summary, proteins = _begin_protein_evidence(
            reference_proteins_path=reference_proteins_path, upload_fasta=query_fasta, work_dir=work_dir,
            gene_index=gene_index)

        _progress(job_id, 78, "Running minimap2")
        paf_path = work_dir / "alignment.paf"
        # A 2 Gb mini-batch mapped bonobo's windows against GRCh38 in 331 s
        # instead of 502 s at minimap2's 500 Mb, with the same PAF and 0.9 GB
        # more memory (FASTA_PIPELINE.md, "Stage times before and after").
        alignment_parameters = {"preset": params.get("preset", "asm10"),
            "threads": int(os.getenv("MINIMAP2_THREADS", "4")), "eqx": True,
            "minibatch": os.getenv("MINIMAP2_MINIBATCH", "2G")}
        # Sequences longer than the window are mapped in overlapping windows and
        # stitched back, so every thread has work and memory stays bounded.
        windowing = {"window": int(os.getenv("MINIMAP2_WINDOW_BP", str(WINDOW_BP))),
                     "overlap": int(os.getenv("MINIMAP2_WINDOW_OVERLAP_BP", str(OVERLAP_BP)))}
        with receipt.stage("minimap2_alignment", secondary=False, cigar=True, **alignment_parameters,
                           **windowing) as stage:
            stage["windowing"] = run_minimap2_windowed(
                target_fasta=target_fasta, query_fasta=query_fasta, output_paf=paf_path, lengths=query_lengths,
                work_dir=windows_dir, runner=run_minimap2, **windowing, **alignment_parameters)
            if not paf_path.is_file():
                raise FileNotFoundError("minimap2 alignment artifact is missing")
            shutil.copyfile(paf_path, out_dir / "alignment.paf")
        params["minimap2_actual"] = {**alignment_parameters, **windowing, "secondary": False, "cigar": True}

        with receipt.stage("gene_cds_projection"):
            _progress(job_id, 90, "Parsing minimap2 output")
            paf_records = parse_paf_file(paf_path, strict=True)
            if not paf_records:
                raise UploadRefused(NO_ALIGNMENTS)
            for record in paf_records:
                if (record.query_name not in query_lengths or record.target_name not in target_lengths
                        or record.query_length != query_lengths[record.query_name]
                        or record.target_length != target_lengths[record.target_name]
                        or not 1 <= record.query_start <= record.query_end <= record.query_length
                        or not 1 <= record.target_start <= record.target_end <= record.target_length):
                    raise ValueError("Alignment coordinates disagree with input FASTA")
            reference_scope = single_sequence_scope(paf_records) if single_sequence else None
            metrics, unaligned_regions = alignment_metrics(
                paf_records, query_lengths, target_lengths,
                min_indel=DIFFERENCE_POLICY["min_indel_length"], reference_scope=reference_scope)
            differences = find_differences(paf_records, unaligned_regions["indels"])
            _progress(job_id, 92, "Finding supported candidate genes on your upload")
            supported, nucleotide_ambiguous = project_genes(genes, paf_records)

        with receipt.stage("miniprot_alignment", **protein_summary.get("parameters", {})) as protein_stage:
            protein_hits = {}
            if proteins is not None:
                _progress(job_id, 94, "Aligning reference proteins to your upload")
                try:
                    protein_hits = parse_miniprot_gff(proteins.wait())
                finally:
                    protein_stage["concurrent_wall_seconds"] = proteins.wall_seconds
        protein_stage.update(outcome=protein_summary["status"], reason=protein_summary.get("reason"))
        if (work_dir / "proteins.gff").is_file():
            shutil.copyfile(work_dir / "proteins.gff", out_dir / "protein_alignment.gff3")
        with receipt.stage("protein_evidence_merging"):
            placements, protein_ambiguous = place_proteins(protein_hits)
            candidates, ambiguous = merge_evidence(
                supported, nucleotide_ambiguous, placements, protein_ambiguous, gene_index,
                contig_lengths=query_lengths,
            )
            # Copies in the reference (a polyploid, a gene family) each land on the
            # upload's one copy: one holds the locus and lists the others.
            candidates, shared_locus = one_gene_per_locus(candidates)

        with receipt.stage("reading_frame_assessment"):
            _progress(job_id, 95, "Checking reading frames of candidate genes")
            # The same pass over the upload measures the GC of its long
            # unaligned regions, for the report, and in windows along every
            # sequence, for the submission map, so neither needs a second read.
            readers, composition = region_readers(unaligned_regions["upload"])
            window_readers, gc_windows, gc_window_size = gc_readers(query_lengths)
            # The miniprot run is ``proteins``; these are the intact genes' translations.
            intact_proteins = {}
            cds_status = assess_cds(
                candidates, query_fasta, reference_fasta_path=target_fasta,
                also_read=combine_readers(readers, window_readers), proteins=intact_proteins,
            )
            unaligned = unaligned_rows(unaligned_regions, composition)
            if set(gc_windows) != set(query_lengths):
                raise ValueError("Upload FASTA no longer contains every scanned sequence")

        with receipt.stage("contamination_screen", threshold_bp=CONTAMINATION_POLICY["threshold_bp"],
                           threads=CONTAMINATION_POLICY["threads"]) as stage:
            _progress(job_id, 97, "Screening for prokaryotic contamination")
            contamination_section = contamination.collect(timeout=None, upload_fasta=query_fasta, out_dir=out_dir)
            if contamination_section["status"] != "completed":
                stage.update(outcome=contamination_section["status"], reason=contamination_section["reason"])

        completeness_section = None
        if completeness.finished():
            completeness_section = _completeness_stage(completeness, receipt, reference_fasta=reference_fasta_path,
                                                       out_dir=out_dir)
        else:
            # Published pending; its stage stays open until compleasm finishes.
            next(s for s in receipt.data["stages"] if s["name"] == "completeness_assessment").update(
                outcome="running", parameters={"lineage": completeness.lineage,
                                               "threads": COMPLETENESS_POLICY["threads"]})

        with receipt.stage("report_generation_artifact_writing"):
            summary = {"reference_genes": total_genes, "supported_genes": len(candidates),
                       "ambiguous_genes": len(ambiguous), "unplaced_reference_genes": unplaced_genes,
                       "shared_locus_genes": len(shared_locus),
                       "unsupported_genes": total_genes - len(candidates) - len(ambiguous) - len(shared_locus),
                       "evidence": evidence_counts(candidates), "cds_status": cds_status,
                       "nucleotide_ambiguous_genes": len(nucleotide_ambiguous),
                       "protein_ambiguous_genes": len(protein_ambiguous)}
            if reference_scope is not None:
                # Denominators cover the reference sequences the upload aligns
                # to; candidates from elsewhere (a translocated piece) still count.
                scoped = {gene_id for gene_id, gene in gene_index.items() if gene["contig"] in reference_scope}
                placed = sum(1 for gene in (*candidates, *ambiguous, *shared_locus) if gene["reference_id"] in scoped)
                summary.update(reference_genes=len(scoped), unsupported_genes=len(scoped) - placed,
                               scope={**scope_section(reference_scope), "whole_reference_genes": total_genes,
                                      "candidates_outside_scope": sum(1 for gene in candidates
                                                                      if gene["reference_id"] not in scoped)})
            gene_payload = {
                "format": "submission-genes-v3", "reference_accession": reference,
                "coordinate_system": "1-based-inclusive", "policy": POLICY,
                "contigs": [{"name": name, "length": length} for name, length in query_lengths.items()],
                "summary": summary,
                "protein_track": {**protein_summary, "proteins_aligned": len(protein_hits),
                                  "placed_genes": len(placements)},
                "genes": candidates,
                "ambiguous": ambiguous,
                "locus_policy": LOCUS_POLICY,
                "shared_locus": shared_locus,
            }
            raw_alignments = build_alignments(
                paf_records,
                target_first=True,
                min_length=int(params.get("min_alignment_length_for_json") or 0),
                min_identity=params.get("min_identity_for_json"),
            )
            alignments = [
                a for a in (
                    _rename_alignment_block(a, target_name_map, query_name_map)
                    for a in raw_alignments
                ) if a is not None
            ]
            lod = build_lod(alignments)

            _progress(job_id, 96, "Building comparison JSON")
            payload = build_comparative_json(
                canonical_pair=canonical,
                requested_pair=canonical,
                target_genome={**target_meta, "chromosomes": target_chromosomes},
                query_genome={**query_meta, "chromosomes": query_chromosomes},
                alignments=alignments,
                lod=lod,
                pipeline_parameters=params,
                generator_version=minimap2_version(),
            )
            # Gene order shows the synteny of pairs too divergent for the alignment.
            matching = receipt.data.get("matching") or {}
            selected = next((c for c in matching.get("candidates", []) if c.get("accession") == reference), None)
            payload["gene_order"] = gene_order_section(candidates, target_lengths, selected,
                                                       aligned_fraction=metrics["upload"]["aligned_fraction"])
            validate_payload(payload)
            atomic_write_json(genes_path, gene_payload)
            atomic_write_json(json_path, payload)

            write_report(out_dir, job_id=job_id, reference=reference, metrics=metrics,
                         upload_scan=upload_scan, reference_scan=reference_scan,
                         gene_index=gene_index, gene_payload=gene_payload,
                         target_lengths=target_lengths, unaligned=unaligned, differences=differences,
                         completeness=completeness_section or completeness.pending(),
                         contamination=contamination_section,
                         reference_contigs=(reference_provenance or {}).get("reference_contigs"),
                         matching=receipt.data.get("matching"), reference_scope=reference_scope,
                         proteins=intact_proteins, gene_order=payload["gene_order"])
            # The results page opens on the upload itself: its own map, with
            # the transferred genes, the alignment and the differences on it.
            write_map(out_dir, build_map(
                job_id=job_id, reference_accession=reference, contigs=list(query_lengths.items()),
                genes=candidates, several_loci=ambiguous, alignments=alignments, unaligned=unaligned["upload"],
                differences=differences,
                reference_names={c["accession"]: c.get("name")
                                 for c in (reference_provenance or {}).get("reference_contigs") or []},
                gc_windows=gc_windows, gc_window_size=gc_window_size,
                gc_fraction=upload_scan["statistics"].get("gc_fraction_acgt")))
            receipt.data["pipeline_parameters"] = params
            receipt.data["software_versions"] = {"minimap2": minimap2_version(), "miniprot": miniprot_version(),
                "sourmash": (receipt.data.get("matching") or {}).get("software_versions", {}).get("sourmash"),
                "compleasm": completeness.version, "python": platform.python_version()}
            receipt.data["artifacts"] = _artifacts(out_dir, [
                name for name in (*REPORT_FILES, *OPTIONAL_ARTIFACTS, "genes.json", "comparison.json")
                if name != "run.receipt.json"])

            _write_metadata(
                out_dir / ".comparison.metadata.pending.json",
                cache_key=label, canonical=canonical, requested=canonical,
                pipeline_parameters=params, target_meta=target_meta, query_meta=query_meta,
                target_chromosomes=target_chromosomes, query_chromosomes=query_chromosomes,
                json_path=json_path, alignment_count=len(alignments),
                lod_summary=[
                    {"min_length": lvl["min_length"], "block_count": len(lvl["blocks"])}
                    for lvl in lod
                ],
            )

        _progress(job_id, 100, f"Comparison done ({len(alignments)} alignments)")
        result = PipelineResult(
            cache_key=label, json_path=json_path, metadata_path=metadata_path,
            canonical=canonical, requested=canonical, cached=False,
            alignment_count=len(alignments), duration_seconds=time.monotonic() - started,
        )
        publish(result)
        if completeness_section is None:
            _finish_completeness(completeness, receipt, reference_fasta=reference_fasta_path, out_dir=out_dir)
        return result
    finally:
        try:
            if proteins is not None:
                proteins.stop()
            if completeness is not None:
                completeness.stop()
            if contamination is not None:
                contamination.stop()
            for source, destination in (("alignment.paf", "alignment.paf"), ("proteins.gff", "protein_alignment.gff3")):
                if (work_dir / source).is_file() and not (out_dir / destination).is_file():
                    shutil.copyfile(work_dir / source, out_dir / destination)
        finally:
            shutil.rmtree(work_dir, ignore_errors=True)
            shutil.rmtree(completeness_dir, ignore_errors=True)
            shutil.rmtree(contamination_dir, ignore_errors=True)
            shutil.rmtree(windows_dir, ignore_errors=True)


SUBMISSION_STAGES = ["comparison_preparation", "minimap2_alignment", "gene_cds_projection",
                     "miniprot_alignment", "protein_evidence_merging", "reading_frame_assessment",
                     "completeness_assessment", "contamination_screen", "report_generation_artifact_writing"]
# Written only when their stage completed; checksummed in the receipt when present.
OPTIONAL_ARTIFACTS = ("protein_alignment.gff3", "transferred_proteins.faa", "busco_full_table.tsv", "contamination.tsv",
                      "completeness_upload.log", "completeness_reference.log")


def run_submission_comparison(*, on_results=None, **kwargs):
    """Persist failure receipts too; metadata is the completion marker.

    ``on_results(result)`` is called once the results are published, which
    may be before completeness finishes (see _run_submission_comparison); this
    returns when it has. A result published before a stopped worker finished
    its completeness has completeness run again here."""
    directory = Path(kwargs["out_dir"])
    directory.mkdir(parents=True, exist_ok=True)
    metadata_path = directory / "comparison.metadata.json"
    metadata = read_optional(metadata_path)
    if metadata and not kwargs.get("force_rebuild"):
        started = time.monotonic()
        required = ["comparison.json", "genes.json"]
        if metadata.get("report_format"):
            required += list(report_files(metadata["report_format"]))
        valid = all((directory / name).is_file() and (directory / name).stat().st_size > 0 for name in required)
        # Historical artifacts remain readable; do not manufacture new provenance.
        if valid and metadata.get("report_format"):
            receipt = read_optional(directory / "run.receipt.json") or {}
            valid = (receipt.get("outcome") == "completed"
                     and receipt.get("request_identity") == _request_identity(kwargs))
            for name, artifact in receipt.get("artifacts", {}).items():
                path = directory / name
                valid = valid and path.is_file() and sha256_file(path) == artifact["sha256"]
        if valid:
            count = metadata.get("alignment_count", 0)
            atomic_write_json(directory / "cache-access.receipt.json", {
                "outcome": "cached", "measurement": "measured", "wall_seconds": time.monotonic() - started,
                "validation": "required artifacts and SHA-256; request/input stat identity" if metadata.get("report_format")
                              else "historical artifact presence only"})
            canonical = (kwargs["reference_accession"], f"user_{kwargs['job_id']}")
            result = PipelineResult(cache_key=canonical[1], json_path=directory / "comparison.json",
                metadata_path=metadata_path, canonical=canonical, requested=canonical, cached=True,
                alignment_count=count, duration_seconds=time.monotonic() - started)
            if on_results is not None:
                on_results(result)
            report = read_optional(directory / "assembly.report.json") or {}
            if (report.get("completeness") or {}).get("status") == "running":
                _resume_completeness(kwargs)
            return result
    metadata_path.unlink(missing_ok=True)
    # A retry must not expose stale raw protein evidence from an earlier attempt.
    for filename in (*REPORT_FILES, *OPTIONAL_ARTIFACTS, "genes.json", "comparison.json"):
        (directory / filename).unlink(missing_ok=True)
    receipt = RunReceipt(directory / "run.receipt.json", SUBMISSION_STAGES, job_id=kwargs["job_id"])
    receipt.data["matching"] = read_optional(directory / "matching.receipt.json")
    receipt.data["orchestration"] = read_optional(directory / "orchestration.receipt.json")
    published = None

    def publish(result):
        nonlocal published
        receipt.finish("completed")
        metadata = read_optional(directory / ".comparison.metadata.pending.json")
        metadata.update(report_format=REPORT_FORMAT, receipt="run.receipt.json",
                        software_versions={**metadata["software_versions"], **receipt.data["software_versions"]})
        atomic_write_json(metadata_path, metadata)
        (directory / ".comparison.metadata.pending.json").unlink(missing_ok=True)
        published = result
        if on_results is not None:
            on_results(result)

    try:
        receipt.data["software_versions"] = {"minimap2": minimap2_version(), "miniprot": miniprot_version(),
            "sourmash": (receipt.data.get("matching") or {}).get("software_versions", {}).get("sourmash"),
            "python": platform.python_version()}
        receipt.data["request_identity"] = _request_identity(kwargs)
        return _run_submission_comparison(**kwargs, receipt=receipt, publish=publish)
    except BaseException as exc:
        if published is not None:
            # The results stand. A stopping worker (SIGTERM) leaves completeness
            # to run again when it restarts; anything else ends it as failed.
            if not isinstance(exc, Exception):
                raise
            logger.exception("Completeness of %s could not be recorded", kwargs["job_id"])
            abandon_completeness(kwargs, f"Completeness could not be recorded: {exc}")
            return published
        metadata_path.unlink(missing_ok=True)
        receipt.finish("timed_out" if isinstance(exc, (TimeoutError, subprocess.TimeoutExpired)) else "failed",
                       error=str(exc)[:1000])
        raise


def _request_identity(kwargs):
    return {"reference": kwargs["reference_accession"], "parameters": kwargs.get("pipeline_parameters") or {},
            "inputs": {key: fingerprint(kwargs[key]) if kwargs.get(key) and Path(kwargs[key]).exists() else None
                       for key in ("upload_fasta_path", "reference_fasta_path", "reference_fai_path",
                                   "reference_genes_path", "reference_proteins_path")},
            "reference_provenance": kwargs.get("reference_provenance")}
