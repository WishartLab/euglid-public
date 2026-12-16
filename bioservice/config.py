"""Runtime configuration loaded from environment variables.

Precedence (highest first):
  1. Real environment variables already set in the shell (e.g. exported by
     foreman/bin/dev, Docker, systemd, Kamal, etc.).
  2. A local ``bioservice/.env`` file (optional; for bioservice-only overrides).
  3. The shared ``euglid/.env`` file at the Rails root (the canonical
     single-source-of-truth for Rails + FastAPI).

This keeps configuration portable across machines: you maintain ONE
``euglid/.env`` file locally (gitignored), and both services read it.
"""
from pathlib import Path

from pydantic_settings import BaseSettings, SettingsConfigDict

_HERE = Path(__file__).resolve().parent
_RAILS_ROOT = _HERE.parent  # euglid/ — the single source of truth for data dirs.
_RAILS_ROOT_ENV = _RAILS_ROOT / ".env"
_LOCAL_ENV = _HERE / ".env"


class Settings(BaseSettings):
    model_config = SettingsConfigDict(
        env_file=(str(_RAILS_ROOT_ENV), str(_LOCAL_ENV)),
        env_file_encoding="utf-8",
        extra="ignore",
        case_sensitive=False,
    )

    # Rails must reach this service at BIO_SERVICE_URL, so bio_service_port and
    # the port in that URL are two halves of one connection — change them
    # together or every pipeline job fails with a connection error.
    bio_service_host: str = "127.0.0.1"
    bio_service_port: int = 8001

    # Enables uvicorn --reload, debug logging, and the localhost CORS origin.
    # Defaults to off so a production server that forgets to set it stays safe;
    # `.env.example` turns it on for development.
    bio_service_debug: bool = False

    # FastAPI executes synchronous pipeline endpoints in AnyIO's worker-thread
    # pool. Keep this explicit (rather than relying on AnyIO's undocumented
    # process-wide default) so one VCF/FASTA request cannot serialize all later
    # submissions. The lifespan hook enforces a minimum of two workers.
    bio_service_thread_limit: int = 40

    rails_base_url: str = "http://localhost:3000"
    bio_service_secret: str = "change-me-in-production-and-share-with-rails"

    # Data layout. Defaults are absolute paths anchored at the Rails root
    # (`euglid/data/...`) — NEVER relative to the bioservice's cwd, otherwise
    # `bin/dev` (which `cd`s into `bioservice/` before launching uvicorn) ends
    # up creating a duplicate `bioservice/data/` tree. All four are still
    # overridable per-environment via DATA_DIR / GENOMES_DIR / UPLOADS_DIR /
    # WORK_DIR in the shared `.env` (or via real env vars in production).
    data_dir: Path = _RAILS_ROOT / "data"
    uploads_dir: Path = _RAILS_ROOT / "data" / "uploads"
    genomes_dir: Path = _RAILS_ROOT / "data" / "genomes"
    work_dir: Path = _RAILS_ROOT / "data" / "work"

    # Non-human variant annotation uses immutable reference bundles. New bundles and
    # the NCBI packages they are built from go to VARIANT_REFERENCE_DIR, else
    # DATA_DIR/variant_references; a bundle published under that default still
    # verifies after VARIANT_REFERENCE_DIR is set (variants.eukaryote_io.bundle_roots).
    # The pipeline host and production must see the directory at the same path.
    variant_reference_dir: Path | None = None
    # A published bundle's downloaded package is deleted unless this is set: the
    # bundle holds its own copies, and a rebuild is a new bundle with a new import.
    variant_reference_keep_inputs: bool = False
    snpeff_jar: Path | None = None
    snpsift_jar: Path | None = None
    snpeff_config: Path | None = None
    java_bin: Path | None = None   # the JVM for those jars; PATH lookup otherwise
    eukaryote_java_heap: str = "4g"
    eukaryote_tool_timeout: int = 21600
    # A result's Parquet tables (variants.eukaryote_tables). The build runs one DuckDB
    # connection per chunk of records on up to `eukaryote_table_workers` threads
    # (0: half the cores, at most 8); each holds one chunk, about 1-2 GB for a
    # 500,000-record catalogue chunk. Queries share one DuckDB instance per process.
    eukaryote_table_workers: int = 0
    eukaryote_table_threads: int = 2
    eukaryote_table_memory: str = "3GB"
    eukaryote_query_threads: int = 4
    eukaryote_query_memory: str = "1GB"

    # GRCh38 reference FASTA for `bcftools norm -f` (indel left-align / parsimony
    # in services.VCFileParser). Provisioned once per bioservice server by
    # scripts/fetch_reference.py. Defaults to `<data_dir>/reference/GRCh38.fa`;
    # override with REFERENCE_FASTA_PATH. When the file is absent, normalization
    # gracefully falls back to multi-allelic splitting only (no left-align).
    reference_fasta_path: Path | None = None

    # --- Variant annotation catalogs ----------------------------------------
    # Everything the annotation service reads off disk lives under one root, so a
    # host is configured by pointing at that root rather than by setting a path
    # per source. Layout under it:
    #
    #   projected/gnomad/{exomes,genomes}/*.vcf.bgz   field-projected gnomAD
    #   projected/dbnsfp/*.projected.gz               column-projected dbNSFP
    #   annovar/{annotate_variation.pl,humandb/}      consequence engine
    #
    # The projected catalogs are built by bioservice/scripts/project_catalogs.sh.
    # They are drop-in substitutes for the raw sources — same loci, same order,
    # same coordinates — carrying only the fields the pipeline reads, which is
    # what makes 825 GB of source fit in roughly 18 GB.
    #
    # Deliberately NOT defaulted to a path that exists on one host: a wrong-but-
    # present default is how a service ends up silently annotating against the
    # wrong reference build. Unset means unavailable, and unavailable is reported.
    variant_catalog_root: Path | None = None
    annovar_root: Path | None = None

    # NCBI credentials (used by DatasetService, NCBIDatasets, UniProt lookups).
    # Read via os.getenv in those modules; declared here so they are picked up
    # from the shared .env file and exported to the process environment.
    ncbi_email: str = ""
    ncbi_api_key: str = ""
    ncbi_api_host: str = "https://api.ncbi.nlm.nih.gov/datasets/v2"

    http_timeout: int = 60

    # Reference-match tunables.
    #
    # `actg_similarity_threshold` NO LONGER GATES THE PIPELINE. It used to be the
    # cutoff below which a submission fell through to de novo annotation, which
    # is gone; every submission is matched to the best available reference
    # regardless of score. The threshold survives purely as a display label: it sets `above_threshold` on each MatchCandidate
    # so the confirmation screen can warn that a match is weak. Changing it
    # changes what the user is warned about, not what runs.
    #
    # `sourmash_ksize` / `sourmash_scaled` are the MinHash sketch parameters and
    # MUST match the parameters the stored reference signatures were built with,
    # or `sourmash compare` finds no common hashes.
    actg_similarity_threshold: float = 0.5
    sourmash_ksize: int = 31
    sourmash_scaled: int = 1000
    # sourmash still emits an ANI estimate when two genomes share only a handful
    # of hashes (an unrelated yeast/human pair reports "77% ANI" from four
    # shared k-mers). Below this max-containment the estimate is noise and is
    # withheld from the candidate rather than shown to the user. At k=31 a
    # containment of 0.01 corresponds to roughly 86% ANI, so anything that can
    # still be aligned meaningfully clears it.
    sourmash_ani_min_containment: float = 0.01
    # Two-tier scoring (pipelines/file_annotation.py): every reference's coarse
    # sketch at this resolution, then the full sketches of the top
    # `sourmash_fine_finalists` by coarse score.
    sourmash_coarse_scaled: int = 10_000
    sourmash_fine_finalists: int = 50
    # Threads for scoring an upload against every reference with branchwater's
    # manysearch (where the plugin is installed; tools/sourmash.py), and
    # processes for reading the reference signatures alongside it. Matching
    # runs inline while a comparison may be aligning on the same host.
    sourmash_search_threads: int = 16
    # Threads hashing the upload's sketch from the sequence the validation scan
    # reads (tools.sourmash.SequenceSketch). Eight keep up with the scan.
    sourmash_sketch_threads: int = 8
    # Threads hashing an upload's six-frame translation for the protein tier
    # (pipelines/file_annotation.py), which runs only when no reference is
    # close at the DNA level. Translating is about ten times the work.
    sourmash_protein_sketch_threads: int = 16
    # The protein tier runs when the best DNA candidate's ANI estimate is below
    # this, or withheld. Leave-one-out over the collection, the DNA ranking's
    # top candidate shared the right taxon 77-88% of the time between the ANI
    # floor and 90%, the protein ranking's 93-97%; at 90% and above they agreed
    # within a point (FASTA_PIPELINE.md, "Protein tier").
    protein_tier_below_ani: float = 0.90

    # Browser-submission (`precheck`) tunables.
    #   precheck_candidate_count : how many ranked references to hand back to
    #     Rails, which stores them and selects the first
    #   precheck_scan_emit_seconds: wall-clock budget between live stat emits. A
    #     time budget rather than a byte budget so emit frequency doesn't scale
    #     with disk throughput (the same file would fire hundreds of times on
    #     NVMe and a handful on a slow network mount).
    precheck_candidate_count: int = 5
    precheck_scan_emit_seconds: float = 2.0

    # Submission comparisons are queued on disk and run by a worker
    # (services/comparison_queue.py): "inline" runs it in a thread of this
    # service; "external" leaves it to comparison_worker.py, the pipeline host's
    # euglid_comparison_worker unit. The queue defaults to WORK_DIR/comparison-queue.
    comparison_worker: str = "inline"
    comparison_queue_dir: Path | None = None
    # Once a comparison's results are out, its completeness (compleasm) runs on
    # while the worker starts the next comparison: at most this many such runs
    # beside it (0 waits for completeness, as the worker first did). Two
    # uploads larger than comparison_large_upload_bytes never run side by side,
    # which would not fit in memory (about 100 GB for one mammal comparison).
    comparison_background_completeness: int = 1
    comparison_large_upload_bytes: int = 1_000_000_000
    # An upload on a network share is copied to WORK_DIR after matching, for
    # the comparison to read (services/upload_copies.py), while this much disk
    # stays free.
    upload_copies: bool = True
    upload_copies_min_free_bytes: int = 50_000_000_000
    # Reference signatures on a network share are copied to WORK_DIR when
    # scoring first reads them, with their MD5, sketch parameters and SHA-256
    # (services/signature_copies.py), while this much disk stays free.
    signature_copies: bool = True
    signature_copies_min_free_bytes: int = 20_000_000_000

    # Helixer de novo gene prediction (services/helixer_queue.py,
    # tools/helixer.py): each prediction is one Hugging Face Job on a GPU,
    # running the lab's helixer_parallel.py in the published Helixer image.
    # Without a token and a namespace this service answers "unavailable"
    # rather than running anything (docs/FASTA_PIPELINE.md, "Helixer gene
    # prediction"; docs/DEPLOYMENT.md, "Helixer on Hugging Face Jobs").
    #   hf_token                  a fine-grained token of that account: start and
    #                             manage Jobs, create repos (its bucket)
    #   helixer_hf_namespace      the account the Jobs run and are billed under
    #   helixer_hf_bucket         the private bucket holding the lab's script and
    #                             the models (assets/) and each run's files
    #                             (runs/); default <namespace>/euglid-helixer
    #   helixer_hf_image          the Helixer image, pinned by digest (0.3.7)
    #   helixer_hf_wrapper_sha256 the lab's helixer_parallel.py; a Job refuses
    #                             any other file
    #   helixer_hf_flavors        GPU types to try, in order
    #   helixer_hf_wait_minutes   how long one may take to start before the
    #                             next is tried (the last keeps waiting)
    #   helixer_hf_timeout        a Job's limit, as Hugging Face takes it
    #   helixer_hf_post_jobs      post-processing jobs; default the type's
    #                             vCPUs minus 4, as the lab's script does
    #   helixer_gpu_slots         Jobs running at once (each is billed)
    #   helixer_worker            "inline" runs the queue in this service,
    #                             "external" leaves it to helixer_worker.py,
    #                             "off" runs none
    hf_token: str | None = None
    helixer_hf_namespace: str | None = None
    helixer_hf_bucket: str | None = None
    helixer_hf_image: str = ("gglyptodon/helixer-docker@sha256:"
                             "ed798e8470876a7ed237c3727bd5df40acd602ceadcb3a9c4e0bfecfca5e648e")
    helixer_hf_wrapper_sha256: str = "ac5d534c9b3545fde64097c4705bb8e77491b190f2478ffb2b6941c00ca8c00d"
    helixer_hf_flavors: str = "a10g-large,a100-large,l40sx1"
    helixer_hf_wait_minutes: float = 15
    helixer_hf_timeout: str = "12h"
    helixer_hf_post_jobs: int | None = None
    helixer_gpu_slots: int = 2
    helixer_worker: str = "inline"
    helixer_queue_dir: Path | None = None

    def model_post_init(self, __context) -> None:
        # Resolve any relative overrides (e.g. `DATA_DIR=./scratch` in .env)
        # against the Rails root so they don't depend on the bioservice's cwd.
        for attr in ("data_dir", "uploads_dir", "genomes_dir", "work_dir"):
            value = getattr(self, attr)
            if not value.is_absolute():
                setattr(self, attr, (_RAILS_ROOT / value).resolve())

        # Reference FASTA defaults under the (now-resolved) data dir; an explicit
        # REFERENCE_FASTA_PATH override is resolved against the Rails root too.
        if self.reference_fasta_path is None:
            self.reference_fasta_path = self.data_dir / "reference" / "GRCh38.fa"
        elif not self.reference_fasta_path.is_absolute():
            self.reference_fasta_path = (_RAILS_ROOT / self.reference_fasta_path).resolve()

        for attr in ("variant_catalog_root", "annovar_root", "comparison_queue_dir", "helixer_queue_dir",
                     "variant_reference_dir"):
            value = getattr(self, attr)
            if value is not None and not Path(value).is_absolute():
                setattr(self, attr, (_RAILS_ROOT / value).resolve())

    def ensure_dirs(self) -> None:
        for d in (self.data_dir, self.uploads_dir, self.genomes_dir, self.work_dir):
            d.mkdir(parents=True, exist_ok=True)
        if self.reference_fasta_path is not None:
            self.reference_fasta_path.parent.mkdir(parents=True, exist_ok=True)

    def export_to_env(self) -> None:
        """Mirror credentials into os.environ so legacy modules that read
        ``os.getenv(...)`` directly (e.g. NCBIDatasets.py) see the values
        even if they were loaded from the .env files rather than the shell."""
        import os

        for key, value in {
            "NCBI_EMAIL": self.ncbi_email,
            "NCBI_API_KEY": self.ncbi_api_key,
            "NCBI_API_HOST": self.ncbi_api_host,
            "BIO_SERVICE_SECRET": self.bio_service_secret,
            "RAILS_BASE_URL": self.rails_base_url,
        }.items():
            if value and not os.environ.get(key):
                os.environ[key] = str(value)


settings = Settings()
settings.ensure_dirs()
settings.export_to_env()
