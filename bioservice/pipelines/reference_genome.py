"""Reference genome build pipeline.

Downloads a genome from NCBI, enriches it with UniProt, generates CGView JSON and
sequence-similarity artifacts, and writes everything Rails needs to ingest into
NDJSON / JSON files in the per-genome data directory. The HTTP response back to
Rails carries only artifact paths — never the full chromosome / gene payload —
so a 12 Mbp eukaryote no longer round-trips as a 13 MB JSON body.

Source-of-truth split:
  * Python (here): NCBI download, UniProt enrichment, CGView, similarity, sourmash.
    Writes: cgview.json.gz, similarity.tsv, genome.sig (existing) +
            chromosomes.jsonl, genes.jsonl, genome_summary.json (new) +
            <accession>.fna.gz and its .fai — the reference FASTA, which is where
            this genome's bases live now that chromosomes.sequence is gone.
  * Ruby (PipelineArtifactIngester): reads the JSON files, bulk-upserts into Postgres,
    and runs SQL UPDATEs that compute per-protein Cys/Met/Trp ratios and per-genome
    aggregates.

Counting letters happens wherever the letters already are. Protein ratios stay in
SQL, because `genes.protein_sequence` is still a column. Per-contig A/C/T/G is
counted here, in the worker that just read the chromosome off disk, because the
column SQL used to count is gone — and sending a whole genome back to Postgres so
it could be tallied and then discarded is what that migration was getting rid of.
"""
from __future__ import annotations

import json
import logging
import os
import shutil
import uuid
from pathlib import Path

from clients import rails_client
from config import settings
from schemas import (
    GenomeSummaryPayload,
    PipelineResult,
    ReferenceGenomeRequest,
)
from services.CGViewTemplate import getTemplate
from services.DatasetService import getChromosomeData
from services.FileStorage import (
    get_genome_data_dir,
    get_similarity_tsv_path,
    resolve_taxonomy_group,
    save_cgview_json,
)
from services.GeneDataUniProt import getGenomeSummary
from services.SeqSimilarity import generate_similarity_data
from services.TaxonomyService import TaxonomyService
from tools.NCBIDatasets import (
    cleanupDatasets,
    downloadGenomeDataset,
    getGenomeSummaryFromNCBI,
)
from pipelines.gene_records import build_gene_artifacts
from pipelines.sourmash_signature import build_proteome_signature, build_signature
from services.cgview_gene_features import replace_gene_features
from services.reference_fasta import write_reference_fasta
from services.assembly_metadata import assembly_metadata_from_report
from services.reference_integrity import sequence_manifest, validate_build
from tools.NCBIDatasets import fetch_sequence_report
from services.artifact_writer import (
    write_chromosomes_jsonl as _write_chromosomes_jsonl,
    write_genome_summary_json as _write_genome_summary_json,
)

logger = logging.getLogger(__name__)


# NCBI `datasets summary taxonomy taxon <id>` classification rank names mapped
# to Genome column names. Yields the proper biological kingdom (e.g. "Fungi")
# for eukaryotes rather than the legacy project's "Eukaryota" mis-mapping.
_NCBI_RANK_TO_COLUMN = {
    "kingdom": "kingdom",
    "phylum":  "phylum",
    "class":   "class_name",
    "order":   "order_name",
    "family":  "family",
    "genus":   "genus",
    "species": "species",
}

def _progress(
    job_id: str,
    progress: int,
    step: str,
    *,
    report_to_rails: bool = True,
) -> None:
    logger.info("[%s] %d%% %s", job_id, progress, step)
    if report_to_rails:
        rails_client.update_progress(job_id, progress, step)


def _band_reporter(
    job_id: str,
    lo: int,
    hi: int,
    *,
    report_to_rails: bool = True,
):
    """Return a callback that maps a 0..1 fraction onto the [lo, hi] percent
    band and reports it as job progress.

    The long-running steps (gene/UniProt enrichment, MMseqs2 similarity) take
    a `progress_cb(fraction, step)` so they can stream sub-progress without
    importing the Rails client themselves. This keeps the Job row (and the
    rake task tailing it) moving instead of sitting pinned at one percentage
    for many minutes.
    """
    span = max(hi - lo, 0)

    def report(fraction: float, step: str) -> None:
        frac = 0.0 if fraction < 0 else 1.0 if fraction > 1 else fraction
        _progress(
            job_id,
            int(lo + span * frac),
            step,
            report_to_rails=report_to_rails,
        )

    return report


def _fetch_taxonomy_classification(tax_id: int) -> dict:
    """Call `datasets summary taxonomy taxon <id>` and return a column-keyed
    classification dict (kingdom / phylum / class_name / order_name / family /
    genus / species)."""
    import subprocess
    cmd = ["datasets", "summary", "taxonomy", "taxon", str(tax_id)]
    api_key = os.getenv("NCBI_API_KEY", "")
    if api_key and api_key != "your_ncbi_api_key":
        cmd.extend(["--api-key", api_key])
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        if result.returncode != 0:
            logger.warning("datasets taxonomy failed for tax_id %s: %s",
                           tax_id, result.stderr[:300])
            return {}
        import json as _json
        data = _json.loads(result.stdout or "{}")
    except Exception as exc:
        logger.warning("datasets taxonomy call for tax_id %s failed: %s", tax_id, exc)
        return {}

    reports = data.get("reports") or []
    if not reports:
        return {}
    classif = (reports[0].get("taxonomy") or {}).get("classification") or {}
    out: dict[str, str] = {}
    for rank, node in classif.items():
        col = _NCBI_RANK_TO_COLUMN.get(rank.lower())
        name = (node or {}).get("name")
        if col and name:
            out[col] = name
    return out


def _extract_ncbi_report(accession: str, summary: dict | None = None) -> dict:
    """Pull Genome-column-ready fields from NCBI.

    Combines:
      1. `datasets summary genome accession <X>` - species, common_name, tax_id,
         assembly metadata (name, level, paired assembly)
      2. `datasets summary taxonomy taxon <tax_id>` - proper classification
         (kingdom/phylum/class/order/family/genus/species) with correct
         biological kingdom (e.g. Fungi for yeast, not Eukaryota).

    Matches the intent of the old Django `get_genome_info_from_ncbi` helper
    while fixing its kingdom-vs-superkingdom rank mis-mapping.

    Pass `summary` to reuse an already-fetched genome summary for `accession`
    (the caller fetches it once for the assembly-level gate); when omitted it is
    fetched here so the helper stays independently callable.
    """
    try:
        summary = summary if summary is not None else getGenomeSummaryFromNCBI(accession)
    except Exception as exc:
        logger.warning("NCBI summary fetch failed for %s: %s", accession, exc)
        return {}

    reports = summary.get("reports") or []
    if not reports:
        return {}

    report        = reports[0]
    organism      = report.get("organism", {}) or {}
    assembly_info = report.get("assembly_info", {}) or {}
    assembly_lvl  = assembly_info.get("assembly_level") or "Unknown"

    # NCBI's own annotation gene counts (annotation_info.stats.gene_counts).
    # These are the authoritative per-category counts and MUST be used for the
    # Genome row's protein_coding/non_coding/pseudogene/other_genes columns:
    # the persisted Gene rows hold only loci on the contigs the map draws, so
    # counting them would omit every gene on an unplaced scaffold.
    # `other` here maps onto the `other_genes` column. Absent (None) when the
    # assembly has no NCBI annotation (e.g. GenBank-only) — callers then fall
    # back to bucketing the persisted rows.
    annotation_info = report.get("annotation_info", {}) or {}
    raw_gene_counts = ((annotation_info.get("stats") or {}).get("gene_counts")) or {}

    def _count(key: str) -> int | None:
        val = raw_gene_counts.get(key)
        return int(val) if val is not None else None

    gene_counts = {
        "genes":          _count("total"),
        "protein_coding": _count("protein_coding"),
        "non_coding":     _count("non_coding"),
        "pseudogene":     _count("pseudogene"),
        "other_genes":    _count("other"),
    } if raw_gene_counts else {}

    # NCBI's common name only. A strain, breed or cultivar is not one: with it as
    # the fallback, 195 genomes read "CSIRO-1", "17X" or "Israel" where the page
    # and the FASTA match panel show a genome's common name before its species.
    common_name = organism.get("common_name") or ""

    # paired_accession in the CLI response lives under `paired_assembly.accession`,
    # not at the top level of assembly_info the old Django code expected.
    paired = (
        assembly_info.get("paired_accession")
        or (assembly_info.get("paired_assembly") or {}).get("accession")
        or None
    )

    tax_id = organism.get("tax_id")
    classification = _fetch_taxonomy_classification(int(tax_id)) if tax_id else {}

    return {
        "species":          organism.get("organism_name") or None,
        "common_name":      common_name or None,
        "organism_id":      int(tax_id) if tax_id else None,
        "paired_accession": paired,
        "genome_name":      assembly_info.get("assembly_name") or None,
        "message":          f"Reference genome from NCBI ({assembly_lvl} assembly)",
        "taxonomy":         classification,
        "gene_counts":      gene_counts,
        # assembly_stats / assembly_info / annotation_info / annotation_release,
        # persisted on the genome row (the same fields the
        # /process/assembly-metadata backfill returns for older genomes).
        **assembly_metadata_from_report(report),
    }


# Only fully-assembled genomes are eligible for annotation. NCBI reports
# `assembly_level` as one of "Complete Genome", "Chromosome", "Scaffold",
# "Contig"; anything below chromosome level is refused before downloading.
ELIGIBLE_ASSEMBLY_LEVELS = {"Chromosome", "Complete Genome"}


def _assembly_level(accession: str, summary: dict | None = None) -> str:
    """Return the NCBI assembly level for `accession` ("Chromosome",
    "Complete Genome", "Scaffold", "Contig") or "Unknown" if it can't be
    determined. Cheap `datasets summary` call — no genome download. Any failure
    yields "Unknown", which the caller treats as ineligible (fail safe).

    Pass `summary` to reuse an already-fetched genome summary for `accession`
    instead of paying for another network round trip."""
    try:
        summary = summary if summary is not None else getGenomeSummaryFromNCBI(accession)
        reports = summary.get("reports") or []
        if not reports:
            return "Unknown"
        assembly_info = reports[0].get("assembly_info", {}) or {}
        return assembly_info.get("assembly_level") or "Unknown"
    except Exception as exc:
        logger.warning("assembly-level lookup failed for %s: %s", accession, exc)
        return "Unknown"


def _attach_taxonomy(summary: dict, accession: str) -> dict:
    """Best-effort taxonomy from the proteomes TSV if present."""
    # Unset, Path("") is the working directory: it exists, and opening it logged
    # "Taxonomy lookup failed ... [Errno 21] Is a directory: '.'" on every build.
    configured = os.getenv("REFERENCE_PROTEOMES_TSV", "").strip()
    tsv = Path(configured)
    if not configured or not tsv.is_file():
        return {}
    import csv
    try:
        with tsv.open("r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row in reader:
                if row.get("Genome assembly ID", "").strip() == accession:
                    lineage = row.get("Taxonomic lineage", "").strip()
                    taxo = TaxonomyService.parse_lineage(lineage) if lineage else {}
                    species = TaxonomyService.extract_species_from_organism(
                        row.get("Organism", "").strip()
                    )
                    return {
                        "proteome_id": row.get("Proteome Id", "").strip() or None,
                        "taxon_mnemonic": row.get("Taxon mnemonic", "").strip() or None,
                        "busco_score": row.get("BUSCO", "").strip() or None,
                        "protein_count": int(row.get("Protein count", "").strip())
                            if row.get("Protein count", "").strip() else None,
                        "taxonomic_lineage": lineage or None,
                        "species": species,
                        **taxo,
                    }
    except Exception as exc:
        logger.warning("Taxonomy lookup failed for %s: %s", accession, exc)
    return {}


# The chromosome / gene / genome-summary artifact writers live in
# services.artifact_writer (imported above as _write_*).


def _nonempty(path: str | None) -> bool:
    """True if `path` is a present, non-empty file."""
    try:
        return bool(path) and os.path.exists(path) and os.path.getsize(path) > 0
    except OSError:
        return False


def _existing_artifact_set(accession: str) -> dict | None:
    """Return the artifact paths for `accession` if a *complete* set is already
    on disk, else None.

    A build that finished the bioservice work but failed during Rails ingest
    leaves all six files in place (the ingester only deletes the NDJSON on
    success), so a retry can reuse them and skip straight to persist. The genome
    dir is auto-discovered across taxonomy groups.
    """
    genome_dir = get_genome_data_dir(accession)
    paths = {
        "cgview_json_path":         os.path.join(genome_dir, "cgview.json.gz"),
        "similarity_tsv_path":      os.path.join(genome_dir, "similarity.tsv"),
        "sourmash_signature_path":  os.path.join(genome_dir, "genome.sig"),
        "chromosomes_jsonl":        os.path.join(genome_dir, "chromosomes.jsonl"),
        "genes_jsonl":              os.path.join(genome_dir, "genes.jsonl"),
        "transcripts_jsonl":        os.path.join(genome_dir, "transcripts.jsonl"),
        "genome_summary_json":      os.path.join(genome_dir, "genome_summary.json"),
        "reference_fasta_path":     os.path.join(genome_dir, f"{accession}.fna.gz"),
        "reference_fai_path":       os.path.join(genome_dir, f"{accession}.fna.gz.fai"),
        "similarity_manifest":      os.path.join(genome_dir, "similarity", "manifest.json"),
        "artifact_dir":             genome_dir,
    }
    # transcripts.jsonl is required so a genes.jsonl the product-report build
    # wrote is never reused as a gene-record file.
    required = ("cgview_json_path", "similarity_tsv_path", "sourmash_signature_path",
                "chromosomes_jsonl", "genes_jsonl", "transcripts_jsonl", "genome_summary_json",
                "reference_fasta_path", "reference_fai_path", "similarity_manifest")
    if not all(_nonempty(paths[k]) for k in required):
        return None
    # Old or invalid handoffs must be rebuilt, never repeatedly reused.
    try:
        with open(paths["genome_summary_json"]) as handle:
            manifest = json.load(handle)["assembly_info"]["reference_sequences"]
        with open(paths["chromosomes_jsonl"]) as handle:
            chromosomes = [json.loads(line) for line in handle if line.strip()]
        import gzip
        with gzip.open(paths["cgview_json_path"], "rt") as handle:
            validate_build(manifest, chromosomes, json.load(handle), paths["reference_fai_path"])
    except (OSError, ValueError, KeyError, TypeError):
        return None
    return paths


def run(req: ReferenceGenomeRequest) -> PipelineResult:
    job_id = req.job_id
    accession = req.accession
    report_to_rails = not req.artifacts_only
    work_id = uuid.uuid4().hex[:8]
    work_dir = settings.work_dir / f"{accession}_{work_id}"
    work_dir.mkdir(parents=True, exist_ok=True)

    try:
        _progress(job_id, 5, "Starting reference build from NCBI", report_to_rails=report_to_rails)

        # Assembly-level gate: only Chromosome / Complete Genome assemblies are
        # eligible. Refuse anything below that BEFORE the expensive download +
        # annotation. Checked on the primary accession, falling back to the
        # paired accession (the download path falls back to it too).
        #
        # Fetch the primary genome summary ONCE here and thread it through the
        # gate and the later NCBI metadata extraction — both need the same
        # `datasets summary genome accession` report. (fetch_genome_summary is
        # also memoized, so any deeper reuse is free too.)
        try:
            primary_summary = getGenomeSummaryFromNCBI(accession)
        except Exception as exc:
            logger.warning("[%s] NCBI summary fetch failed for %s: %s",
                           job_id, accession, exc)
            primary_summary = None

        level = _assembly_level(accession, summary=primary_summary)
        if level not in ELIGIBLE_ASSEMBLY_LEVELS and req.paired_accession:
            level = _assembly_level(req.paired_accession)
        if level not in ELIGIBLE_ASSEMBLY_LEVELS:
            logger.info("[%s] refusing %s: assembly level %r not eligible",
                        job_id, accession, level)
            shutil.rmtree(work_dir, ignore_errors=True)
            return PipelineResult(
                job_id=job_id, success=False, skipped=True, accession=accession,
                error=(f"Skipped: assembly level '{level}' is not "
                       "Chromosome or Complete Genome"),
            )

        # Resume: if a prior build already produced the full artifact set (e.g.
        # it failed during Rails ingest, which leaves the files in place), reuse
        # it and skip straight to persist. FORCE_REGENERATE bypasses this.
        if os.getenv("FORCE_REGENERATE", "").lower() not in {"1", "true", "yes"}:
            cached = _existing_artifact_set(accession)
            if cached:
                logger.info("[%s] reusing complete artifact set for %s — skipping compute",
                            job_id, accession)
                _progress(job_id, 95, "Reusing cached artifacts", report_to_rails=report_to_rails)
                with open(cached["genome_summary_json"], encoding="utf-8") as fh:
                    summary_data = json.load(fh)
                summary_data.pop("artifacts", None)
                shutil.rmtree(work_dir, ignore_errors=True)
                return PipelineResult(
                    job_id=job_id, success=True, accession=accession,
                    genome=GenomeSummaryPayload(**summary_data),
                    artifacts={
                        "cgview_json_path":     cached["cgview_json_path"],
                        "similarity_tsv_path":  cached["similarity_tsv_path"],
                        "sourmash_signature_path": cached["sourmash_signature_path"],
                        "chromosomes_jsonl":    cached["chromosomes_jsonl"],
                        "genes_jsonl":          cached["genes_jsonl"],
                        "transcripts_jsonl":    cached["transcripts_jsonl"],
                        "genome_summary_json":  cached["genome_summary_json"],
                        "reference_fasta_path": cached["reference_fasta_path"],
                        "reference_fai_path":   cached["reference_fai_path"],
                        "artifact_dir":         cached["artifact_dir"],
                    },
                )

        _progress(job_id, 15, "Preparing CGView template", report_to_rails=report_to_rails)
        cgview = getTemplate(accession)

        _progress(job_id, 25, "Downloading genome dataset from NCBI", report_to_rails=report_to_rails)
        download_acc = accession
        try:
            downloadGenomeDataset(download_acc, str(work_dir))
        except Exception as download_err:
            if req.paired_accession:
                logger.info("[%s] primary download failed, trying paired %s",
                            job_id, req.paired_accession)
                download_acc = req.paired_accession
                downloadGenomeDataset(download_acc, str(work_dir))
            else:
                raise download_err
        _progress(job_id, 40, "Genome dataset downloaded", report_to_rails=report_to_rails)

        _progress(job_id, 42, "Fetching NCBI summary (species, taxonomy, assembly)", report_to_rails=report_to_rails)
        # Reuse the summary fetched for the gate when the download used the
        # primary accession; if it fell back to the paired accession, let the
        # helper fetch that one (memoized, so still at most one call).
        ncbi_report = _extract_ncbi_report(
            download_acc,
            summary=primary_summary if download_acc == accession else None,
        )

        _progress(job_id, 45, "Processing genome summary (NCBI + UniProt)", report_to_rails=report_to_rails)
        genome_summary_wrapped, cgview1, organism_id = getGenomeSummary(
            download_acc, cgview, str(work_dir)
        )
        # getGenomeSummary returns {"genome_summary": {...}} - unwrap it.
        genome_summary = genome_summary_wrapped.get("genome_summary", {}) \
            if isinstance(genome_summary_wrapped, dict) else {}
        # Prefer organism tax_id from NCBI report if getGenomeSummary didn't find one.
        organism_id = organism_id or ncbi_report.get("organism_id")

        _progress(job_id, 55, "Processing chromosome data", report_to_rails=report_to_rails)
        chromosome_data, cgview2 = getChromosomeData(
            download_acc, cgview1, str(work_dir)
        )
        manifest = sequence_manifest(fetch_sequence_report(download_acc), download_acc)
        validate_build(manifest, chromosome_data, cgview2)

        # The set of chromosome accessions that were actually persisted as
        # contigs. Loci on anything else (unplaced scaffolds, alt loci, patches)
        # are skipped so they don't leak into the CGView JSON or the genes table
        # referencing a contig that isn't in the viewer.
        valid_chromosomes = {
            chrom.get("chr_accession")
            for chrom in (chromosome_data or [])
            if chrom.get("chr_accession")
        }

        # One record per annotated locus, the same pass the refresh_annotation
        # backfill runs (pipelines/gene_records.py), so a new genome and a
        # rebuilt one have identical rows.
        _progress(job_id, 58, "Building gene records (annotation, UniProt, InterPro)",
                  report_to_rails=report_to_rails)
        package_dir = work_dir / "ncbi_dataset" / "data" / download_acc
        gene_files = {
            "gff": str(package_dir / "genomic.gff"),
            "rna": str(package_dir / "rna.fna") if (package_dir / "rna.fna").exists() else None,
            "protein": str(package_dir / "protein.faa") if (package_dir / "protein.faa").exists() else None,
        }
        gene_band = _band_reporter(job_id, 58, 80, report_to_rails=report_to_rails)
        gene_artifacts = build_gene_artifacts(
            download_acc, gene_files, out_dir=work_dir / "gene_records", work_dir=work_dir,
            valid_seqids=sorted(valid_chromosomes), organism_id=organism_id,
            progress=lambda pct, step: gene_band(pct / 100, step),
        )
        replace_gene_features(cgview2, gene_artifacts["features"])
        cgview3 = cgview2

        _progress(job_id, 81, "Resolving taxonomy group", report_to_rails=report_to_rails)
        # Merge taxonomy from three sources, in priority order:
        #   1. UniProt reference proteomes TSV (most complete: proteome_id, BUSCO, lineage)
        #   2. NCBI tax_lineage (kingdom/phylum/class/order/family/genus/species)
        #   3. Anything getGenomeSummary might have inferred (fallback)
        uniprot_taxonomy = _attach_taxonomy(genome_summary, accession)
        taxonomy: dict = {}
        taxonomy.update(ncbi_report.get("taxonomy") or {})
        taxonomy.update({k: v for k, v in uniprot_taxonomy.items() if v})
        taxonomy_group = resolve_taxonomy_group(taxonomy)
        logger.info("[%s] taxonomy group resolved to %r", job_id, taxonomy_group)

        _progress(job_id, 83, "Generating sequence similarity data", report_to_rails=report_to_rails)
        similarity_tsv_path: str | None = None
        cached_similarity = get_similarity_tsv_path(accession, taxonomy_group)
        # Reuse a previously computed similarity.tsv if it's already on disk.
        # MMseqs2 all-vs-all on a vertebrate proteome is the longest single step
        # in this pipeline (~30-60 min for human), so when a Rails-side ingest
        # crashes mid-build (e.g. libpq OOM on chr1) we want the retry to skip
        # alignment instead of paying for it again. Set FORCE_REGENERATE=1 to
        # force a fresh run regardless of cache.
        if (os.getenv("FORCE_REGENERATE", "").lower() not in {"1", "true", "yes"}
                and os.path.exists(cached_similarity)
                and os.path.getsize(cached_similarity) > 0):
            similarity_tsv_path = cached_similarity
            logger.info("[%s] reusing cached similarity.tsv (%d bytes) at %s",
                        job_id, os.path.getsize(cached_similarity), cached_similarity)
        else:
            similarity_tsv_path = generate_similarity_data(
                download_acc, str(work_dir), output_tsv_path=cached_similarity,
                taxonomy=taxonomy_group, valid_chromosomes=valid_chromosomes,
                progress_cb=_band_reporter(job_id, 83, 94, report_to_rails=report_to_rails),
            )

        _progress(job_id, 94, "Indexing protein similarity and building overview", report_to_rails=report_to_rails)
        from services.similarity_artifacts import protein_catalog, build as build_similarity
        similarity_contigs = [
            {"id": chrom["chr_accession"], "label": chrom.get("name") or chrom.get("chr_name") or chrom["chr_accession"],
             "length": int(chrom.get("sequence_length") or len(chrom.get("sequence") or ""))}
            for chrom in chromosome_data
        ]
        package_dir = work_dir / "ncbi_dataset" / "data" / download_acc
        proteins = protein_catalog(package_dir / "genomic.gff", similarity_contigs, package_dir / "protein.faa")
        provenance_path = Path(similarity_tsv_path + ".provenance.json")
        build_similarity(similarity_tsv_path, proteins, similarity_contigs, accession,
                         json.loads(provenance_path.read_text()) if provenance_path.exists() else None)

        _progress(job_id, 95, "Saving CGView JSON", report_to_rails=report_to_rails)
        cgview_json_path = save_cgview_json(accession, cgview3, taxonomy=taxonomy_group)

        # The reference FASTA is where every later read of this genome's bases
        # comes from — Rails' ReferenceSequence, the variant pipeline's REF
        # checks, miniprot in a submission. It is assembled from the NCBI
        # per-chromosome files still sitting in work_dir, so it has to happen
        # before the cleanup below. Not best-effort: a genome whose sequence was
        # never written to disk has nowhere else to keep it now that
        # `chromosomes.sequence` is gone, and silently building one would leave a
        # reference that looks complete and reads empty.
        _progress(job_id, 95, "Writing reference FASTA", report_to_rails=report_to_rails)
        fasta_artifacts = write_reference_fasta(
            accession,
            [
                (chrom["chr_accession"], chrom["fna_path"])
                for chrom in (chromosome_data or [])
                if chrom.get("chr_accession") and chrom.get("fna_path")
            ],
            get_genome_data_dir(accession, taxonomy_group),
        )
        logger.info("[%s] wrote reference FASTA %s", job_id,
                    fasta_artifacts["reference_fasta_path"])
        validate_build(manifest, chromosome_data, cgview3, fasta_artifacts["reference_fai_path"])

        # Sketch the matching signatures: the genome from the reference FASTA
        # just written (the per-chromosome download holds no whole-genome
        # file), the proteome from the package's protein.faa. Best-effort: a
        # failure here must not sink the whole build; genomes:build_signatures
        # makes them later.
        _progress(job_id, 95, "Building sourmash signatures", report_to_rails=report_to_rails)
        sourmash_signature_path: str | None = None
        proteome_signature_path: str | None = None
        try:
            sourmash_signature_path = str(build_signature(
                fasta_artifacts["reference_fasta_path"], accession, force=True))
        except Exception as exc:
            logger.warning("[%s] sourmash signature step failed, continuing: %s",
                           job_id, exc)
        try:
            proteome_signature_path = str(build_proteome_signature(
                package_dir / "protein.faa", accession, Path(fasta_artifacts["reference_fasta_path"]).parent))
        except Exception as exc:
            logger.warning("[%s] proteome signature step failed, continuing: %s",
                           job_id, exc)

        # Build the genome summary the Ruby ingester reads. Whole-genome A/C/T/G
        # aggregates are still summed in Ruby/SQL, but from the per-contig counts
        # in chromosomes.jsonl rather than from stored sequence, which no longer
        # exists in Postgres. Gene-type COUNTS come straight from NCBI's
        # annotation stats (gene_counts above): the persisted Gene rows hold
        # only loci on the contigs the map draws, so NCBI's numbers are the
        # authority for what's displayed above the map.
        ncbi_gene_counts = ncbi_report.get("gene_counts") or {}
        summary_payload = GenomeSummaryPayload(
            accession_number=accession,
            genes=ncbi_gene_counts.get("genes") or 0,
            protein_coding=ncbi_gene_counts.get("protein_coding") or 0,
            non_coding=ncbi_gene_counts.get("non_coding") or 0,
            pseudogene=ncbi_gene_counts.get("pseudogene") or 0,
            other_genes=ncbi_gene_counts.get("other_genes") or 0,
            # Use NCBI's full organism name for display (matches old project's
            # step-7 behaviour where `genome_name` is overwritten with it).
            genome_name=ncbi_report.get("species")
                        or genome_summary.get("genome_name")
                        or accession,
            common_name=ncbi_report.get("common_name"),
            species=ncbi_report.get("species"),
            paired_accession=ncbi_report.get("paired_accession")
                             or genome_summary.get("paired_accession"),
            message=ncbi_report.get("message"),
            sequence_length=str(genome_summary.get("sequence_length", "0")),
            chromosome_count=int(genome_summary.get("chromosome_count", 0) or 0),
            organism_id=organism_id,
            cgview_json_path=cgview_json_path,
            similarity_tsv_path=similarity_tsv_path,
            sourmash_signature_path=sourmash_signature_path,
            proteome_signature_path=proteome_signature_path,
            taxonomy=taxonomy,
            assembly_stats=ncbi_report.get("assembly_stats") or {},
            assembly_info={**(ncbi_report.get("assembly_info") or {}), "reference_sequences": manifest},
            annotation_info=ncbi_report.get("annotation_info") or {},
            annotation_release=ncbi_report.get("annotation_release"),
            **fasta_artifacts,
        )

        # Artifact-only backfills stop here. The three persistent files have
        # already been written under settings.genomes_dir (from the shared
        # .env), and Rails deliberately will not invoke PipelineArtifactIngester
        # for this response. Avoid leaving chromosome/gene handoff files that
        # imply there is database work waiting to be ingested.
        if req.artifacts_only:
            _progress(job_id, 99, "Cleaning up work directory", report_to_rails=False)
            try:
                cleanupDatasets(str(work_dir))
            except Exception:
                pass
            shutil.rmtree(work_dir, ignore_errors=True)
            return PipelineResult(
                job_id=job_id,
                success=True,
                accession=accession,
                genome=summary_payload,
                artifacts={
                    "cgview_json_path": cgview_json_path or "",
                    "similarity_tsv_path": similarity_tsv_path or "",
                    "sourmash_signature_path": sourmash_signature_path or "",
                    "proteome_signature_path": proteome_signature_path or "",
                    **fasta_artifacts,
                    "artifact_dir": get_genome_data_dir(accession, taxonomy_group),
                },
            )

        _progress(job_id, 96, "Writing artifacts to disk", report_to_rails=report_to_rails)
        artifact_dir = get_genome_data_dir(accession, taxonomy_group)
        os.makedirs(artifact_dir, exist_ok=True)
        chromosomes_jsonl_path  = os.path.join(artifact_dir, "chromosomes.jsonl")
        genes_jsonl_path        = os.path.join(artifact_dir, "genes.jsonl")
        transcripts_jsonl_path  = os.path.join(artifact_dir, "transcripts.jsonl")
        genome_summary_json_path = os.path.join(artifact_dir, "genome_summary.json")

        n_chrom = _write_chromosomes_jsonl(chromosomes_jsonl_path, chromosome_data or [])
        shutil.move(gene_artifacts["genes_jsonl"], genes_jsonl_path)
        shutil.move(gene_artifacts["transcripts_jsonl"], transcripts_jsonl_path)
        n_genes = gene_artifacts["genes_written"]
        _write_genome_summary_json(genome_summary_json_path, summary_payload)
        logger.info("[%s] wrote %d chromosomes, %d genes to %s",
                    job_id, n_chrom, n_genes, artifact_dir)

        _progress(job_id, 99, "Cleaning up work directory", report_to_rails=report_to_rails)
        try:
            cleanupDatasets(str(work_dir))
        except Exception:
            pass
        shutil.rmtree(work_dir, ignore_errors=True)

        # The HTTP response back to Rails is now tiny: only the small genome
        # summary, plus filesystem paths to the bulky NDJSON files. Rails reads
        # the files directly from the shared volume on the same host, so the
        # 12+ Mbp of sequence data never traverses an HTTP socket.
        return PipelineResult(
            job_id=job_id,
            success=True,
            accession=accession,
            genome=summary_payload,
            chromosomes=[],
            genes=[],
            artifacts={
                "cgview_json_path":     cgview_json_path or "",
                "similarity_tsv_path":  similarity_tsv_path or "",
                "sourmash_signature_path": sourmash_signature_path or "",
                "proteome_signature_path": proteome_signature_path or "",
                "chromosomes_jsonl":    chromosomes_jsonl_path,
                "genes_jsonl":          genes_jsonl_path,
                "transcripts_jsonl":    transcripts_jsonl_path,
                "genome_summary_json":  genome_summary_json_path,
                **fasta_artifacts,
                "artifact_dir":         artifact_dir,
            },
        )

    except Exception as exc:
        logger.exception("[%s] reference pipeline failed", job_id)
        shutil.rmtree(work_dir, ignore_errors=True)
        return PipelineResult(job_id=job_id, success=False, error=str(exc))
