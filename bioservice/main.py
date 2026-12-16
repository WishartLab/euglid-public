"""Euklid Bioinformatics Microservice — FastAPI entry point.

Pure processing service: no database access, no ORM.
Reads reference data and pushes progress via HTTP to Rails using a shared secret.
Final results are returned in the HTTP response; Rails Sidekiq persists them.
Submission comparisons, which can run for hours, are queued instead and run by a
worker apart from this service (services/comparison_queue.py).
"""
from __future__ import annotations

import logging
import subprocess
import threading
from contextlib import asynccontextmanager
from pathlib import Path

import anyio.to_thread
from fastapi import FastAPI, Header, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, JSONResponse

from config import settings
from pipelines import (
    assembly_metadata,
    comparative,
    file_annotation,
    gene_records,
    gene_structures,
    gene_xrefs,
    helixer_merge,
    helixer_prediction,
    tidy_map,
    reference_genome,
    sourmash_signature,
    submission_map,
    vcf_normalize,
    vcf_processing,
)
from schemas import (
    AssemblyFetchRequest,
    AssemblyFetchResult,
    SimilarityBuildRequest,
    SimilarityQueryRequest,
    StructureMutantRequest,
    StructureMutantResponse,
    StructureResolveRequest,
    StructureResolveResponse,
    EukaryoteVcfRequest,
    EukaryoteExportRequest,
    EukaryoteExportResult,
    EukaryoteResultQuery,
    EukaryoteUpgradeRequest,
    EukaryoteUpgradeResult,
    VariantReferencePrepareRequest,
    VariantReferencePrepareResult,
    VariantReferenceImportRequest,
    VariantReferenceImportResult,
    ComparativeJobRequest,
    ComparativeJobResponse,
    ComparisonSubmissionRequest,
    HelixerMergeRequest,
    HelixerMergeResult,
    HelixerSubmissionRequest,
    FileAnnotationRequest,
    AssemblyMetadataRequest,
    AssemblyMetadataResult,
    GeneRecordsRequest,
    GeneRecordsResult,
    GeneStructureRequest,
    GeneStructureResult,
    GeneXrefsRequest,
    GeneXrefsResult,
    TidyMapRequest,
    TidyMapResult,
    SubmissionMapRequest,
    SubmissionMapResult,
    GenomeSummaryBatchItem,
    GenomeSummaryBatchRequest,
    GenomeSummaryBatchResponse,
    PipelineResult,
    ReferenceGenomeRequest,
    SourmashSignatureRequest,
    SourmashSignatureResult,
    VcfDetailsRequest,
    VcfBuildTableRequest,
    VcfExportRequest,
    VcfNormalizeRequest,
    VcfNormalizeResult,
    VcfProcessRequest,
    VcfRangeRequest,
    AnnotateRequest,
    AnnotateResponse,
    VariantHealthResponse,
    DenovoGateRequest,
    DenovoGateResult,
    ExomiserRequest,
    ExomiserResult,
    HomozygosityRequest,
    HomozygosityResult,
    RelatednessRequest,
    RelatednessResult,
    ReportPdfRequest,
    ReportPdfResult,
    StructuralRequest,
    StructuralResult,
)
from services import comparison_queue, helixer_queue, upload_copies
from services.VCFileParser import VCFileProcessor
from tools import denovo_gate, exomiser, helixer, homozygosity, relatedness, report_pdf, structural
from tools.NCBIDatasets import (
    AssemblyUnavailable,
    fetch_genome_summaries_batch,
    fetch_submission_assembly,
    getGenomeSummaryFromNCBI,
)

logging.basicConfig(
    level=logging.DEBUG if settings.bio_service_debug else logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)
logger = logging.getLogger(__name__)


_BIOSERVICE_DIR = Path(__file__).resolve().parent
_LEGACY_DATA_DIRS = (
    _BIOSERVICE_DIR / "data",
    _BIOSERVICE_DIR / "mmseqs_work",
)


def _warn_about_legacy_data_dirs() -> None:
    """Log a loud warning if a stale ``bioservice/data/`` (or
    ``bioservice/mmseqs_work/``) tree is still on disk after the data-dir
    migration. They're never written to anymore — the bioservice's
    ``settings.*_dir`` paths are absolute and point at the Rails-root
    ``data/`` tree — but the leftovers can confuse new contributors. Run
    ``rake genomes:relocate_paths`` (or just ``rm -rf``) to clear them.
    """
    canonical_data = settings.data_dir.resolve()
    for legacy in _LEGACY_DATA_DIRS:
        if legacy.exists() and legacy.resolve() != canonical_data:
            logger.warning(
                "Legacy data tree detected at %s — the bioservice now writes "
                "to %s. The leftover tree is unused and safe to delete.",
                legacy, canonical_data,
            )


@asynccontextmanager
async def lifespan(app: FastAPI):
    # All pipeline routes below are deliberately regular `def` handlers:
    # FastAPI/Starlette dispatches them to AnyIO's worker pool, allowing one
    # long VCF or FASTA preparation to run without blocking another request.
    # Make that capacity explicit and never permit a configuration that would
    # accidentally serialize user submissions.
    thread_limit = max(2, settings.bio_service_thread_limit)
    anyio.to_thread.current_default_thread_limiter().total_tokens = thread_limit
    logger.info("Bio service starting on %s:%s", settings.bio_service_host, settings.bio_service_port)
    logger.info("Bio service synchronous worker-thread limit: %s", thread_limit)
    logger.info("Rails base URL: %s", settings.rails_base_url)
    logger.info("Data dir: %s", settings.data_dir.resolve())
    _warn_about_legacy_data_dirs()
    worker_stop = threading.Event()
    if settings.comparison_worker == "inline":
        threading.Thread(target=comparison_queue.work, args=(worker_stop, comparative.run_submission_comparison),
                         kwargs={"abandon": comparative.abandon_completeness, "sweep": upload_copies.sweep},
                         name="comparison-worker", daemon=True).start()
        logger.info("Submission comparisons run in this service (queue %s)", comparison_queue.queue_dir())
    else:
        logger.info("Submission comparisons run in comparison_worker.py (queue %s)", comparison_queue.queue_dir())
    # Helixer predictions (each a Hugging Face Job) are started and followed
    # inline, in helixer_worker.py where that is its own unit, or nowhere
    # ("off") on a host that only queues them.
    if settings.helixer_worker == "inline":
        threading.Thread(target=helixer_queue.work, args=(worker_stop, helixer_prediction.run_prediction),
                         name="helixer-worker", daemon=True).start()
        logger.info("Helixer predictions run in this service (queue %s)", helixer_queue.queue_dir())
    yield
    worker_stop.set()
    logger.info("Bio service shutting down")


app = FastAPI(
    title="Euklid Bioinformatics Service",
    description="Stateless bioinformatics pipeline runner for the Euklid Rails app",
    version="1.0.0",
    lifespan=lifespan,
)

# Only Rails calls this service (server-to-server, with the shared secret), so
# the allowed origin is just RAILS_BASE_URL. The localhost fallback is a
# convenience for hitting /docs from a browser during development and must not
# be present in production, where RAILS_BASE_URL is the public HTTPS host.
_allowed_origins = [settings.rails_base_url]
if settings.bio_service_debug and "http://localhost:3000" not in _allowed_origins:
    _allowed_origins.append("http://localhost:3000")

app.add_middleware(
    CORSMiddleware,
    allow_origins=_allowed_origins,
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)


def _require_secret(x_bio_service_secret: str | None) -> None:
    """Constant-time-ish shared secret check on every pipeline endpoint."""
    if not x_bio_service_secret or x_bio_service_secret != settings.bio_service_secret:
        raise HTTPException(status_code=401, detail="Invalid or missing bio service secret")


@app.post("/variants/eukaryote/reference-inputs", response_model=VariantReferenceImportResult)
def import_eukaryote_reference(req: VariantReferenceImportRequest, x_bio_service_secret: str | None = Header(default=None)):
    _require_secret(x_bio_service_secret)
    from variants.eukaryote_import import import_reference
    try:
        return import_reference(req)
    except Exception as exc:
        logger.exception("NCBI variant reference import failed")
        return VariantReferenceImportResult(success=False, error=str(exc))


@app.post("/variants/eukaryote/reference", response_model=VariantReferencePrepareResult)
def prepare_eukaryote_reference(req: VariantReferencePrepareRequest, x_bio_service_secret: str | None = Header(default=None)):
    _require_secret(x_bio_service_secret)
    from variants.eukaryote_reference import prepare
    try:
        return prepare(req)
    except Exception as exc:
        logger.exception("Eukaryote reference preparation failed")
        return VariantReferencePrepareResult(success=False, error=str(exc))


@app.post("/process/eukaryote-vcf", response_model=PipelineResult)
def process_eukaryote_vcf(req: EukaryoteVcfRequest, x_bio_service_secret: str | None = Header(default=None)):
    _require_secret(x_bio_service_secret)
    from pipelines.eukaryote_vcf import run
    return run(req)


# A published result's reads, answered from its Parquet tables on the host that
# holds the files (BIO_SERVICE_URL). A missing or outdated artifact is a 409 the
# page can explain; a bad parameter a 400.
_RESULT_READS = ("summary", "rows", "density", "position", "detail", "region",
                 "map/variants", "map/density", "map/genes")


def _result_read(op: str, req: EukaryoteResultQuery):
    from variants import eukaryote_results
    handler = getattr(eukaryote_results, op.replace("map/", "map_"))
    try:
        return handler(req)
    except LookupError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


for _op in _RESULT_READS:
    def _endpoint(req: EukaryoteResultQuery, x_bio_service_secret: str | None = Header(default=None), _op=_op):
        _require_secret(x_bio_service_secret)
        return _result_read(_op, req)
    app.post(f"/variants/eukaryote/results/{_op}", name=f"eukaryote_result_{_op.replace('/', '_')}")(_endpoint)


@app.post("/variants/eukaryote/results/export", response_model=EukaryoteExportResult)
def export_eukaryote_selection(req: EukaryoteExportRequest, x_bio_service_secret: str | None = Header(default=None)):
    """A saved filter's records as a bgzipped VCF, on the pipeline host."""
    _require_secret(x_bio_service_secret)
    from pipelines.eukaryote_vcf import export
    try:
        return export(req.job_id, req.manifest_path, req.selection_id, req.filters.model_dump(exclude_none=True, exclude_defaults=True))
    except Exception as exc:
        logger.exception("Eukaryote selection export failed")
        return EukaryoteExportResult(success=False, error=str(exc))


@app.post("/variants/eukaryote/results/upgrade", response_model=EukaryoteUpgradeResult)
def upgrade_eukaryote_result(req: EukaryoteUpgradeRequest, x_bio_service_secret: str | None = Header(default=None)):
    """Builds the tables for a result published as JSON pages, on the pipeline host."""
    _require_secret(x_bio_service_secret)
    from pipelines.eukaryote_vcf import upgrade
    try:
        return EukaryoteUpgradeResult(success=True, manifest_path=upgrade(req.job_id, req.manifest_path))
    except Exception as exc:
        logger.exception("Eukaryote result upgrade failed")
        return EukaryoteUpgradeResult(success=False, error=str(exc))


@app.get("/health")
def health() -> dict[str, str]:
    return {"status": "healthy", "service": "euklid-bioservice"}


@app.get("/accession/{accession}/summary")
def get_accession_summary(
    accession: str,
    x_bio_service_secret: str | None = Header(default=None),
) -> dict:
    """Return NCBI's `datasets summary genome accession <X>` JSON verbatim.

    Used by Rails' GET /api/genomes/lookup/:accession to populate the preview
    modal for genomes that aren't fully built locally.
    """
    _require_secret(x_bio_service_secret)
    try:
        return getGenomeSummaryFromNCBI(accession)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except TimeoutError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc
    except Exception as exc:
        logger.exception("NCBI summary lookup failed for %s", accession)
        raise HTTPException(status_code=502, detail=str(exc)) from exc


@app.post("/genomes/fetch-assembly", response_model=AssemblyFetchResult)
def genomes_fetch_assembly(
    req: AssemblyFetchRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> AssemblyFetchResult:
    """Download the assembly a FASTA submission names by accession, as NCBI
    packages it, to zip_path (GenomeAccessionFetch in Rails).

    An assembly NCBI does not have, one over the size limit, or NCBI out of
    reach answers success=false with a message for the submitter. NCBI refusing
    the request itself (an invalid NCBI_API_KEY) or any other fault is a 502.
    """
    _require_secret(x_bio_service_secret)
    logger.info("fetch-assembly: %s to %s", req.accession, req.zip_path)
    try:
        fetched = fetch_submission_assembly(req.accession, req.zip_path, req.max_sequence_length)
    except AssemblyUnavailable as exc:
        logger.info("fetch-assembly: %s unavailable (%s): %s", req.accession, exc.reason, exc)
        return AssemblyFetchResult(success=False, reason=exc.reason, error=str(exc))
    except Exception as exc:
        logger.exception("fetch-assembly failed for %s", req.accession)
        raise HTTPException(status_code=502, detail=str(exc)) from exc
    return AssemblyFetchResult(success=True, **fetched)


@app.post("/genomes/summary-batch", response_model=GenomeSummaryBatchResponse)
def genomes_summary_batch(
    req: GenomeSummaryBatchRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> GenomeSummaryBatchResponse:
    """Look up assembly metadata for many accessions in ONE `datasets summary`
    call, for the bulk rake pre-filter.

    Returns one item per input accession (order preserved). An input is matched
    to an NCBI report by its own accession, its current (superseded->latest)
    accession, or its paired RefSeq/GenBank accession, so a stale accession
    still resolves. Inputs NCBI can't find come back with `found=false`.
    """
    _require_secret(x_bio_service_secret)
    try:
        reports = fetch_genome_summaries_batch(req.accessions)
    except TimeoutError as exc:
        raise HTTPException(status_code=503, detail=str(exc)) from exc
    except Exception as exc:
        logger.exception("NCBI batch summary lookup failed")
        raise HTTPException(status_code=502, detail=str(exc)) from exc

    # Index reports by every accession they can be reached under.
    by_accession: dict[str, dict] = {}
    for report in reports:
        assembly_info = report.get("assembly_info", {}) or {}
        paired = (
            assembly_info.get("paired_accession")
            or (assembly_info.get("paired_assembly") or {}).get("accession")
        )
        for key in (report.get("accession"), report.get("current_accession"), paired):
            if key:
                by_accession.setdefault(key, report)

    items: list[GenomeSummaryBatchItem] = []
    for acc in req.accessions:
        report = by_accession.get(acc)
        if not report:
            items.append(GenomeSummaryBatchItem(input_accession=acc, found=False))
            continue
        assembly_info = report.get("assembly_info", {}) or {}
        organism = report.get("organism", {}) or {}
        paired = (
            assembly_info.get("paired_accession")
            or (assembly_info.get("paired_assembly") or {}).get("accession")
        )
        items.append(GenomeSummaryBatchItem(
            input_accession=acc,
            found=True,
            assembly_level=assembly_info.get("assembly_level"),
            current_accession=report.get("current_accession"),
            paired_accession=paired,
            organism_name=organism.get("organism_name"),
        ))

    return GenomeSummaryBatchResponse(items=items)


@app.post("/process/reference-genome", response_model=PipelineResult)
def process_reference_genome(
    req: ReferenceGenomeRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> PipelineResult:
    _require_secret(x_bio_service_secret)
    return reference_genome.run(req)


@app.post("/process/file-annotation", response_model=PipelineResult)
def process_file_annotation(
    req: FileAnnotationRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> PipelineResult:
    _require_secret(x_bio_service_secret)

    # Scan + match runs inline so the caller gets an immediate answer. This is
    # the whole pipeline for a submission: a validation error, a reference
    # match, or a pause for the user to choose a reference.
    return file_annotation.run(req)


@app.post("/process/vcf", response_model=PipelineResult)
def process_vcf(
    req: VcfProcessRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> PipelineResult:
    _require_secret(x_bio_service_secret)
    return vcf_processing.run(req)


@app.post("/process/vcf-normalize", response_model=VcfNormalizeResult)
def process_vcf_normalize(
    req: VcfNormalizeRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> VcfNormalizeResult:
    """Normalize a human VCF, or normalize and merge a trio, before Rails ingests it.

    A problem with the submitted files comes back as success=false with a message
    for the submitter. A missing tool is a 500.
    """
    _require_secret(x_bio_service_secret)
    try:
        return vcf_normalize.run(req)
    except RuntimeError as exc:
        logger.exception("VCF normalization failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/vcf/range")
def vcf_range(
    req: VcfRangeRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> dict:
    """Query a processed submission's normalized VCF for variants in an
    absolute-coordinate range. Reads the per-job artifacts on the shared volume;
    no DB access. Used by Rails' GET /api/uploads/:job_id/variants/range."""
    _require_secret(x_bio_service_secret)
    processor = VCFileProcessor(req.vcf_file_path)
    if not Path(processor.manifest_path).exists():
        raise HTTPException(status_code=404, detail="Processed VCF artifacts not found")
    try:
        return processor.query_range(
            req.abs_start, req.abs_end,
            max_variants=req.max_variants, types=req.types,
        )
    except Exception as exc:
        logger.exception("vcf range query failed for %s", req.vcf_file_path)
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/vcf/details")
def vcf_details(
    req: VcfDetailsRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> dict:
    """Fetch full per-variant detail records (genotype/zygosity/quality +
    ClinVar) for specific absolute positions from a submission's normalized
    VCF. Used by Rails' GET /api/uploads/:job_id/variants/details."""
    _require_secret(x_bio_service_secret)
    try:
        processor = VCFileProcessor(req.vcf_file_path)
        return processor.query_details(req.abs_positions)
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc
    except Exception as exc:
        logger.exception("vcf details query failed for %s", req.vcf_file_path)
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/vcf/build_table")
def vcf_build_table(
    req: VcfBuildTableRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> dict:
    """Build (or rebuild) the researcher table artifact from a submission's
    normalized VCF. Lazy fallback for uploads processed before the table
    existed. Used by Rails' GET /api/uploads/:job_id/variants/table on a miss."""
    _require_secret(x_bio_service_secret)
    processor = VCFileProcessor(req.vcf_file_path)
    if not Path(processor.manifest_path).exists():
        raise HTTPException(status_code=404, detail="Processed VCF artifacts not found")
    try:
        path = processor.build_table()
        return {"table_path": path}
    except Exception as exc:
        logger.exception("vcf build_table failed for %s", req.vcf_file_path)
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/vcf/export_vcf")
def vcf_export_vcf(
    req: VcfExportRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> dict:
    """Export the given absolute positions as a valid VCF (header + records)
    from a submission's normalized VCF. Used by Rails' VCF export."""
    _require_secret(x_bio_service_secret)
    processor = VCFileProcessor(req.vcf_file_path)
    if not Path(processor.normalized_vcf_path).exists():
        raise HTTPException(status_code=404, detail="Processed VCF artifacts not found")
    try:
        return {"vcf": processor.query_export_vcf(req.abs_positions)}
    except Exception as exc:
        logger.exception("vcf export failed for %s", req.vcf_file_path)
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/process/gene-structures", response_model=GeneStructureResult)
def process_gene_structures(
    req: GeneStructureRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> GeneStructureResult:
    """Re-download an assembly's GFF3 and emit its transcript/exon structure.

    Enrichment-only: it adds exon/intron structure for genes that are already
    in Postgres. It never rewrites `cgview.json.gz` and retains nothing new
    under `data/genomes/` — the GFF3 is scratch, and `transcripts.jsonl` is
    consumed and deleted by the Rails ingester.
    """
    _require_secret(x_bio_service_secret)
    return gene_structures.run(req)


@app.post("/process/gene-records", response_model=GeneRecordsResult)
def process_gene_records(
    req: GeneRecordsRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> GeneRecordsResult:
    """Rebuild a built genome's gene rows from its own annotation.

    Downloads the GFF3 with the transcript and protein FASTA, joins UniProt and
    InterPro, and writes genes.jsonl and transcripts.jsonl for Rails to
    ingest; with `rewrite_cgview` the map's gene features are rebuilt from the
    same records.
    """
    _require_secret(x_bio_service_secret)
    return gene_records.run(req)


@app.post("/process/gene-xrefs", response_model=GeneXrefsResult)
def process_gene_xrefs(
    req: GeneXrefsRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> GeneXrefsResult:
    """Re-read a built genome's NCBI gene reports and return the link-out
    identifiers the gene-record pass now keeps: the nomenclature authority's
    ID, Ensembl's gene ID and NCBI Ortholog membership.

    Gene reports only, returned inline: no package download, no UniProt,
    nothing written under `data/genomes/`. Rails merges them into
    `genes.xrefs`.
    """
    _require_secret(x_bio_service_secret)
    return gene_xrefs.run(req)


@app.post("/process/tidy-map", response_model=TidyMapResult)
def process_tidy_map(
    req: TidyMapRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> TidyMapResult:
    """Bring one stored map to the eukaryote conventions: no GC skew, and
    protein-coding genes under "Protein-coding (+ strand)" and "(− strand)".

    Reads and rewrites the map file Rails names (it must lie under shared data
    storage), and only when something changes.
    """
    _require_secret(x_bio_service_secret)
    return tidy_map.run(req)


@app.post("/process/submission-map", response_model=SubmissionMapResult)
def process_submission_map(
    req: SubmissionMapRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> SubmissionMapResult:
    """Write the submission map of a completed FASTA result saved before
    comparisons wrote one, from the artifacts in its upload directory.

    Artifacts only: the upload FASTA is gone, so the map has no GC plot. A map
    the comparison pipeline wrote is left as it is.
    """
    _require_secret(x_bio_service_secret)
    return submission_map.run(req)


@app.post("/process/assembly-metadata", response_model=AssemblyMetadataResult)
def process_assembly_metadata(
    req: AssemblyMetadataRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> AssemblyMetadataResult:
    """Re-read an assembly's NCBI summary and sequence reports and return the
    assembly/annotation metadata plus per-chromosome names, roles and molecule
    types, for genomes built before the reference build recorded them.

    Metadata-only: two `datasets summary` calls, no package download, nothing
    written under `data/genomes/`. Rails persists the response.
    """
    _require_secret(x_bio_service_secret)
    return assembly_metadata.run(req)


@app.post("/process/sourmash-signature", response_model=SourmashSignatureResult)
def process_sourmash_signature(
    req: SourmashSignatureRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> SourmashSignatureResult:
    _require_secret(x_bio_service_secret)
    return sourmash_signature.run(req)


# ---------------------------------------------------------------------------
# Comparative two-genome alignment endpoints.
#
# These are intentionally *synchronous* — they run minimap2 inline inside the
# request rather than spinning up an internal job queue. Rails Sidekiq is the
# authoritative job runner for the rest of this codebase (see CLAUDE.md) and
# enforcing that pattern keeps the bioservice stateless.
#
# The bioservice does still own a JSON cache on disk keyed by the canonical
# accession pair: a request for an already-built pair short-circuits the
# pipeline. Rails calls POST /comparative/jobs from a Sidekiq job, blocks
# until the response, then serves the cached JSON to the browser.
# ---------------------------------------------------------------------------


def _comparative_result_response(
    *, cache_key: str, canonical: tuple[str, str], requested: tuple[str, str],
    cached: bool, alignment_count: int | None, duration: float | None,
) -> ComparativeJobResponse:
    status = "cached" if cached else "completed"
    return ComparativeJobResponse(
        status=status,
        cache_key=cache_key,
        canonical=list(canonical),
        requested=list(requested),
        result_url=f"/comparative/results/{cache_key}",
        metadata_url=f"/comparative/results/{cache_key}/metadata",
        alignment_count=alignment_count,
        duration_seconds=duration,
        cached=cached,
    )


@app.post("/comparative/submissions", status_code=202)
def queue_submission_comparison(
    req: ComparisonSubmissionRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> dict:
    """Queue a submission comparison (an uploaded FASTA against its matched
    reference) and answer at once with its state; see services/comparison_queue.py.
    Rails' ReferenceComparisonJob queues it and ReferenceComparisonPollJob polls
    GET /comparative/submissions/{job_id} until it finishes."""
    _require_secret(x_bio_service_secret)
    if not req.query_fasta_path or not req.job_id:
        raise HTTPException(status_code=400, detail="A submission comparison needs query_fasta_path and job_id")
    request = dict(
        reference_accession=req.target_accession,
        upload_fasta_path=req.query_fasta_path,
        reference_fasta_path=req.reference_fasta_path,
        reference_fai_path=req.reference_fai_path,
        reference_genes_path=req.reference_genes_path,
        reference_proteins_path=req.reference_proteins_path,
        reference_signature_path=req.reference_signature_path,
        reference_provenance=req.reference_provenance,
        job_id=req.job_id,
        out_dir=req.out_dir or str(settings.uploads_dir / req.job_id),
        force_rebuild=req.force_rebuild,
        pipeline_parameters=req.pipeline_parameters,
    )
    try:
        comparison_queue.enqueue(req.job_id, request, attempt=req.attempt)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    return comparison_queue.status(req.job_id)


@app.get("/comparative/submissions/{job_id}")
def submission_comparison_status(job_id: str, x_bio_service_secret: str | None = Header(default=None)) -> dict:
    """A queued submission comparison's state: queued (with how many are ahead),
    running (with whether its worker is alive, and its results once they are
    published while completeness still runs), completed (with its result),
    failed (with its error), cancelled, or unknown."""
    _require_secret(x_bio_service_secret)
    try:
        return comparison_queue.status(job_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/comparative/submissions/{job_id}/cancel")
def cancel_submission_comparison(job_id: str, x_bio_service_secret: str | None = Header(default=None)) -> dict:
    """Cancel a submission comparison and answer with its state. One still
    queued never runs; one running is stopped within a few seconds and is
    cancelled once it has. Rails cancels it when its job is cancelled
    (ReferenceComparisonCancelJob), and removes the upload only after."""
    _require_secret(x_bio_service_secret)
    try:
        return comparison_queue.cancel(job_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/helixer/submissions", status_code=202)
def queue_helixer_prediction(
    req: HelixerSubmissionRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> dict:
    """Queue Helixer for one FASTA submission and answer at once with its
    state; see services/helixer_queue.py. Without a Hugging Face token and
    account, or for a lineage Helixer has no model for, it answers
    ``unavailable`` with the reason and queues nothing. Rails'
    HelixerPredictionJob queues it and HelixerPollJob polls
    GET /helixer/submissions/{job_id}."""
    _require_secret(x_bio_service_secret)
    try:
        directory = helixer_prediction.upload_dir(req.out_dir, req.job_id)
        helixer_prediction.upload_fasta(req.upload_fasta_path, directory)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    try:
        helixer.check(req.lineage)
    except helixer.Unavailable as exc:
        return {"job_id": req.job_id, "attempt": req.attempt, "state": "unavailable", "reason": str(exc)}
    request = dict(job_id=req.job_id, upload_fasta_path=req.upload_fasta_path, lineage=req.lineage,
                   out_dir=str(directory), species=req.species or req.job_id)
    try:
        helixer_queue.enqueue(req.job_id, request, attempt=req.attempt)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    return helixer_queue.status(req.job_id)


@app.get("/helixer/submissions/{job_id}")
def helixer_prediction_status(job_id: str, x_bio_service_secret: str | None = Header(default=None)) -> dict:
    """A Helixer prediction's state: queued (with how many must finish first),
    running (with whether its worker is alive and its step on Hugging Face),
    completed (with its result), failed (with its error), cancelled, or
    unknown."""
    _require_secret(x_bio_service_secret)
    try:
        return helixer_queue.status(job_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/helixer/submissions/{job_id}/cancel")
def cancel_helixer_prediction(job_id: str, x_bio_service_secret: str | None = Header(default=None)) -> dict:
    """Cancel a Helixer prediction and answer with its state. One still queued
    never runs; one running is stopped within a few seconds, with its Hugging
    Face Job."""
    _require_secret(x_bio_service_secret)
    try:
        return helixer_queue.cancel(job_id)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.get("/helixer/health")
def helixer_health(x_bio_service_secret: str | None = Header(default=None)) -> dict:
    """What Helixer would run with: the Hugging Face account, bucket, image and
    the lab's script, each GPU type with its price, each lineage model and
    whether it is usable, what stops it running, and the queue (rake
    helixer:check prints it)."""
    _require_secret(x_bio_service_secret)
    return {**helixer.installation(), "worker": settings.helixer_worker, "queue": helixer_queue.counts()}


@app.post("/process/helixer-merge", response_model=HelixerMergeResult)
def process_helixer_merge(req: HelixerMergeRequest, x_bio_service_secret: str | None = Header(default=None)):
    """Add a finished Helixer prediction to a completed comparison's results
    (pipelines/helixer_merge.py). Running it again gives the same files."""
    _require_secret(x_bio_service_secret)
    return helixer_merge.run(req)


@app.post("/comparative/jobs", response_model=ComparativeJobResponse)
def comparative_jobs(
    req: ComparativeJobRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> ComparativeJobResponse:
    """Build (or return cached) `cgview-comparative-v1` JSON for a genome pair.

    Synchronous: returns 200 once the pipeline has completed, within
    BioServiceClient's default timeout. A submission comparison (an uploaded
    FASTA) is queued through POST /comparative/submissions instead.
    """
    _require_secret(x_bio_service_secret)
    if req.query_fasta_path:
        raise HTTPException(status_code=400, detail="Queue submission comparisons with POST /comparative/submissions")
    try:
        # Fast path first — avoids spinning up worker threads / locks for
        # repeat requests on the same pair.
        cached = comparative.lookup_cached(
            req.target_accession, req.query_accession,
            allow_self_compare=req.allow_self_compare,
        )
        if cached and not req.force_rebuild:
            with cached.json_path.open("r", encoding="utf-8") as fh:
                import json as _json
                alignment_count = len(_json.load(fh).get("alignments") or [])
            return _comparative_result_response(
                cache_key=cached.cache_key,
                canonical=cached.canonical,
                requested=(req.target_accession, req.query_accession),
                cached=True,
                alignment_count=alignment_count,
                duration=0.0,
            )

        result = comparative.run(
            req.target_accession,
            req.query_accession,
            force_rebuild=req.force_rebuild,
            debug_keep_intermediates=req.debug_keep_intermediates,
            allow_self_compare=req.allow_self_compare,
            job_id=req.job_id,
        )
        return _comparative_result_response(
            cache_key=result.cache_key,
            canonical=result.canonical,
            requested=result.requested,
            cached=result.cached,
            alignment_count=result.alignment_count,
            duration=result.duration_seconds,
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=502, detail=f"Upstream data missing: {exc}") from exc
    except TimeoutError as exc:
        raise HTTPException(status_code=504, detail=str(exc)) from exc
    except RuntimeError as exc:
        logger.exception("comparative pipeline failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.get("/comparative/results/{cache_key}")
def comparative_result(
    cache_key: str,
    x_bio_service_secret: str | None = Header(default=None),
):
    """Stream the cached `cgview-comparative-v1` JSON to the caller.

    Rails typically reads the file directly off the shared volume rather than
    pulling it back through HTTP, but exposing this endpoint lets the React
    side load the artifact through the Rails reverse-proxy in setups where
    the volume isn't mounted at the web layer.
    """
    _require_secret(x_bio_service_secret)
    json_path, _ = comparative.cache_paths(cache_key)
    if not json_path.exists():
        raise HTTPException(status_code=404, detail=f"No comparative cache for {cache_key}")
    return FileResponse(
        path=str(json_path),
        media_type="application/json",
        filename=json_path.name,
    )


@app.get("/comparative/results/{cache_key}/metadata")
def comparative_metadata(
    cache_key: str,
    x_bio_service_secret: str | None = Header(default=None),
):
    """Return the sidecar metadata JSON for a cached comparative result."""
    _require_secret(x_bio_service_secret)
    _, meta_path = comparative.cache_paths(cache_key)
    if not meta_path.exists():
        raise HTTPException(status_code=404, detail=f"No metadata sidecar for {cache_key}")
    import json as _json
    with meta_path.open("r", encoding="utf-8") as fh:
        return JSONResponse(content=_json.load(fh))


if __name__ == "__main__":
    import uvicorn
    uvicorn.run(
        "main:app",
        host=settings.bio_service_host,
        port=settings.bio_service_port,
        reload=settings.bio_service_debug,
        log_level="debug" if settings.bio_service_debug else "info",
    )


# --- Variant annotation -------------------------------------------------------
#
# The catalogs are large and their tabix handles are worth keeping open, so the
# annotator is built once per process rather than per request. Availability is
# still evaluated on every call, so a catalog that appears (or is removed) after
# start-up is picked up without a restart.
_variant_annotator = None


def _similarity_path(raw: str) -> Path:
    path = Path(raw).resolve()
    roots = [settings.data_dir.resolve(), settings.genomes_dir.resolve()]
    if not any(path.is_relative_to(root) for root in roots):
        raise HTTPException(status_code=422, detail="Similarity artifact must be under shared data storage")
    return path


@app.post("/similarity/build")
def similarity_build(req: SimilarityBuildRequest, x_bio_service_secret: str | None = Header(default=None)):
    _require_secret(x_bio_service_secret)
    import json
    from services.similarity_artifacts import build
    try:
        tsv = _similarity_path(req.tsv_path)
        catalog = json.loads(_similarity_path(req.catalog_path).read_text())
        provenance_path = _similarity_path(str(tsv) + ".provenance.json")
        provenance = json.loads(provenance_path.read_text()) if provenance_path.exists() else None
        overview = build(tsv, catalog["proteins"], catalog["contigs"], req.accession, provenance)
        return {"success": True, "version": overview["version"], "counts": overview["counts"]}
    except (ValueError, KeyError, OSError) as error:
        raise HTTPException(status_code=422, detail=str(error)) from error


@app.post("/similarity/query")
def similarity_query(req: SimilarityQueryRequest, x_bio_service_secret: str | None = Header(default=None)):
    _require_secret(x_bio_service_secret)
    import sqlite3
    from services.similarity_artifacts import query
    if (req.start is None) != (req.stop is None) or (req.start and req.start > req.stop):
        raise HTTPException(status_code=422, detail="Provide an ordered start and stop together")
    try:
        options = req.model_dump(exclude={"tsv_path"})
        return query(_similarity_path(req.tsv_path), **options)
    except FileNotFoundError as error:
        raise HTTPException(status_code=404, detail="Similarity artifacts or match unavailable") from error
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error)) from error
    except sqlite3.Error as error:
        raise HTTPException(status_code=503, detail="Similarity query unavailable; narrow the filters or rebuild artifacts") from error


@app.post("/structures/resolve", response_model=StructureResolveResponse)
def structures_resolve(req: StructureResolveRequest, x_bio_service_secret: str | None = Header(default=None)):
    """The PDB chain and AlphaFold DB model that show one residue of a protein,
    fetched into the shared structure cache, with their superposition. With no
    `position`, the ones that show the whole protein (a gene card).

    Interactive (Rails calls it when a reviewer opens a variant or a gene's
    structure), so it stays on BIO_SERVICE_URL. 422 when the variant disagrees with the stored protein;
    502 when neither PDBe nor AlphaFold DB could be reached. "No structure" is
    a 200 with an empty list and notes saying why.
    """
    _require_secret(x_bio_service_secret)
    from services.structure_resolve import resolve
    from tools.structure_sources import StructureSourceError
    try:
        return resolve(**req.model_dump())
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error)) from error
    except StructureSourceError as error:
        logger.warning("Structure lookup failed for %s: %s", req.uniprot_accession, error)
        raise HTTPException(status_code=502, detail=f"Structure sources unavailable: {error}") from error


@app.post("/structures/mutant", response_model=StructureMutantResponse)
def structures_mutant(req: StructureMutantRequest, x_bio_service_secret: str | None = Header(default=None)):
    """A missense variant modelled on its wild-type structure, with the processed
    wild type beside it (services/structure_mutant.py). Batch work, seconds to a
    minute or so, so Rails calls it from a Sidekiq job on BIO_SERVICE_PIPELINE_URL.
    A request that cannot be modelled (wrong residue, no substitution, a path
    outside its directory) is a 422 that says why; anything else is a 500."""
    _require_secret(x_bio_service_secret)
    from services.structure_mutant import build
    try:
        return build(**req.model_dump())
    except ValueError as error:
        raise HTTPException(status_code=422, detail=str(error)) from error
    except Exception as error:
        logger.exception("Mutant model failed for %s residue %s", req.template, req.residue)
        raise HTTPException(status_code=500, detail=f"The model could not be built: {type(error).__name__}") from error


def _annotator():
    global _variant_annotator
    if _variant_annotator is None:
        from variants.annotate import BatchAnnotator, build_sources
        from variants.catalogs import Catalogs

        catalogs = Catalogs(
            settings.variant_catalog_root,
            settings.annovar_root,
            settings.reference_fasta_path,
        )
        _variant_annotator = (BatchAnnotator(build_sources(catalogs)), catalogs)
    return _variant_annotator


@app.get("/variants/health", response_model=VariantHealthResponse)
def variants_health(
    x_bio_service_secret: str | None = Header(default=None),
) -> VariantHealthResponse:
    """What this host can annotate against, and why anything missing is missing."""
    _require_secret(x_bio_service_secret)
    _, catalogs = _annotator()
    return VariantHealthResponse(
        sources=[
            {"name": s.name, "available": s.available, "detail": s.detail}
            for s in catalogs.report()
        ],
        usable=catalogs.available_sources(),
    )


@app.post("/variants/annotate", response_model=AnnotateResponse)
def variants_annotate(
    req: AnnotateRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> AnnotateResponse:
    """Annotate a batch of loci.

    `results` is sparse: a locus no source knows about is omitted entirely, which
    means "looked up, nothing known" — a normal outcome rather than an error.

    Callers should send loci grouped by contig and sorted by position. Every
    catalog is position-sorted BGZF behind tabix, so an ordered batch is one
    forward pass per contig while a scattered one is thousands of random seeks.
    """
    _require_secret(x_bio_service_secret)
    annotator, _ = _annotator()
    loci = [locus.model_dump() for locus in req.loci]
    logger.info("annotate: %d loci, sources=%s, predictors=%s, run=%s",
                len(loci), req.sources or "all", req.predictors, req.run_id)
    payload = annotator.annotate(loci, req.sources, predictors=req.predictors)
    return AnnotateResponse(**payload)


@app.post("/variants/exomiser", response_model=ExomiserResult)
def variants_exomiser(
    req: ExomiserRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> ExomiserResult:
    """Rank a run's variants by the patient's phenotype with Exomiser, over the
    whole VCF the run was ingested from.

    A host without Exomiser answers success=false with unavailable=true, and a
    request Exomiser cannot be given (no HPO terms, a proband outside the
    pedigree) success=false with the reason. Exomiser not finishing is a 500
    with the end of its log.
    """
    _require_secret(x_bio_service_secret)
    try:
        tool = exomiser.resolve()
    except exomiser.ExomiserUnavailable as exc:
        return ExomiserResult(success=False, unavailable=True, error=str(exc))
    vcf = Path(req.vcf_path)
    if not vcf.is_file():
        return ExomiserResult(success=False, error=f"no such VCF: {vcf}")
    logger.info("exomiser: %s, %d HPO terms, %d in pedigree", vcf, len(req.hpo_terms), len(req.pedigree))
    try:
        result = exomiser.run(tool, vcf=vcf, work_dir=Path(req.work_dir), proband=req.proband,
                              sex=req.sex, pedigree=[person.model_dump() for person in req.pedigree],
                              hpo_terms=req.hpo_terms)
    except ValueError as exc:
        return ExomiserResult(success=False, error=str(exc))
    except (exomiser.ExomiserFailed, subprocess.TimeoutExpired) as exc:
        logger.exception("Exomiser failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    return ExomiserResult(success=True, **result)


@app.post("/variants/homozygosity", response_model=HomozygosityResult)
def variants_homozygosity(
    req: HomozygosityRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> HomozygosityResult:
    """Runs of homozygosity (bcftools roh) for the proband, and uniparental
    disomy (upd) when both parents are in the file. A file that is missing or not
    indexed is an answer; a tool that fails is a 500 with its message."""
    _require_secret(x_bio_service_secret)
    vcf = Path(req.vcf_path)
    if not vcf.is_file():
        return HomozygosityResult(success=False, error=f"no such VCF: {vcf}")
    if not (Path(f"{vcf}.tbi").is_file() or Path(f"{vcf}.csi").is_file()):
        return HomozygosityResult(success=False, error=f"{vcf.name} has no index, which reading it by chromosome needs")
    try:
        result = homozygosity.run(vcf, Path(req.work_dir), req.proband, req.mother, req.father)
    except homozygosity.HomozygosityFailed as exc:
        logger.exception("Homozygosity analysis failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    return HomozygosityResult(success=True, **result)


@app.post("/variants/relatedness", response_model=RelatednessResult)
def variants_relatedness(
    req: RelatednessRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> RelatednessResult:
    """somalier's relatedness between every pair of the run's samples, which the
    family check reads against the declared pedigree. A missing file, or a host
    without somalier, its sites or the reference, is an answer; a run that
    fails is a 500 with somalier's message."""
    _require_secret(x_bio_service_secret)
    vcf = Path(req.vcf_path)
    if not vcf.is_file():
        return RelatednessResult(success=False, error=f"no such VCF: {vcf}")
    try:
        result = relatedness.run(vcf, Path(req.work_dir), [sample.model_dump() for sample in req.samples])
    except relatedness.RelatednessFailed as exc:
        logger.exception("Relatedness check failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    return RelatednessResult(success=True, **result)


@app.post("/variants/denovo-gate", response_model=DenovoGateResult)
def variants_denovo_gate(
    req: DenovoGateRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> DenovoGateResult:
    """slivar's de novo test for the run's trio: the records whose reads support
    a de novo call, as a table the de novo gate reads. A missing file, a host
    without slivar, or a run without both parents is an answer; a run that
    fails is a 500 with bcftools' or slivar's message."""
    _require_secret(x_bio_service_secret)
    vcf = Path(req.vcf_path)
    if not vcf.is_file():
        return DenovoGateResult(success=False, error=f"no such VCF: {vcf}")
    try:
        result = denovo_gate.run(vcf, Path(req.work_dir), [sample.model_dump() for sample in req.samples])
    except denovo_gate.DenovoGateFailed as exc:
        logger.exception("De novo gate failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    return DenovoGateResult(success=True, **result)


@app.post("/reports/pdf", response_model=ReportPdfResult)
def reports_pdf(
    req: ReportPdfRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> ReportPdfResult:
    """A case report's HTML as a PDF, with WeasyPrint. A missing HTML file or a
    host without WeasyPrint is an answer with its reason; a render that fails
    is a 500 with WeasyPrint's message."""
    _require_secret(x_bio_service_secret)
    html = Path(req.html_path)
    if not html.is_file():
        return ReportPdfResult(success=False, error=f"no such report HTML: {html}")
    if report_pdf.binary() is None:
        return ReportPdfResult(success=False, error="WeasyPrint is not installed on this host "
                                                    "(the `weasyprint` conda env, or WEASYPRINT_BIN)")
    try:
        receipt = report_pdf.render(html, Path(req.pdf_path))
    except report_pdf.ReportPdfFailed as exc:
        logger.exception("Report PDF failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    return ReportPdfResult(success=True, pdf_path=receipt["pdf_path"], receipt=receipt)


@app.post("/variants/structural", response_model=StructuralResult)
def variants_structural(
    req: StructuralRequest,
    x_bio_service_secret: str | None = Header(default=None),
) -> StructuralResult:
    """AnnotSV over the run's structural records and stranger over the proband's
    repeat calls. A missing file is an answer; a host without either tool says
    so in the receipt; a tool that fails is a 500 with its message."""
    _require_secret(x_bio_service_secret)
    vcf = Path(req.vcf_path)
    if not vcf.is_file():
        return StructuralResult(success=False, error=f"no such VCF: {vcf}")
    try:
        result = structural.run(vcf, Path(req.work_dir), req.proband)
    except structural.StructuralFailed as exc:
        logger.exception("Structural analysis failed")
        raise HTTPException(status_code=500, detail=str(exc)) from exc
    return StructuralResult(success=True, **result)
