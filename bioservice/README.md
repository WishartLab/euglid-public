# EUGLID bioservice

The bioservice is EUGLID's stateless FastAPI execution service. It runs
bioinformatics tools, writes artifacts to shared storage, and communicates
results and progress to the Rails application. Rails remains the sole owner of
PostgreSQL and durable job state.

Canonical documentation:

- [Local setup](../README.md)
- [Architecture](../docs/ARCHITECTURE.md)
- [FASTA pipeline](../docs/FASTA_PIPELINE.md)
- [Variant pipeline](../docs/VARIANT_PIPELINE.md)
- [NCBI reference data](../docs/NCBI_REFERENCE_DATA.md)
- [Production deployment](../docs/DEPLOYMENT.md)

## Local setup

From `euglid/bioservice/`:

```bash
conda env create -f environment.yaml
conda activate euglid
pytest
EUGLID_REQUIRE_TOOLS=1 pytest   # fail, rather than skip, if sourmash/minimap2/miniprot are missing
```

From the Rails root (`euglid/`), `bin/dev` starts uvicorn on
`http://127.0.0.1:8001` by default, or the next free port if 8001 is taken.
Use the bioservice URL printed at startup. Verify the default with:

```bash
curl http://localhost:8001/health
```

The shared `euglid/.env` is the default configuration source for Rails and the
bioservice. A `bioservice/.env` may override bioservice-only values. Keep these
cross-service values aligned:

- `BIO_SERVICE_SECRET`
- `BIO_SERVICE_URL`
- `BIO_SERVICE_HOST` / `BIO_SERVICE_PORT`
- `RAILS_BASE_URL`
- `DATA_DIR`, `GENOMES_DIR`, `UPLOADS_DIR`, and `WORK_DIR`

## Responsibilities

The live pipelines provide:

- NCBI reference-genome ingestion and artifact generation;
- FASTA scanning, sourmash reference ranking, minimap2 comparison, and
  reference-annotation transfer (CDS projection plus miniprot protein placement);
- GRCh38 VCF normalization, ClinVar annotation, and variant artifacts; and
- comparative genome artifact generation used by submission results.

De novo gene prediction is not a supported product path, and the service has
no code for it.

## Layout

```text
bioservice/
  main.py             FastAPI application and endpoint authentication
  config.py           environment-driven settings
  schemas.py          request and response contracts
  clients/            Rails internal API client
  pipelines/          pipeline orchestration
  services/           parsers and artifact builders
  tools/              external command wrappers
  tests/              pytest suite
```

All protected endpoints require `X-Bio-Service-Secret`. Progress is sent to
Rails with `PATCH /api/internal/jobs/:id/progress`; pipeline results return as
`PipelineResult` payloads. Cross-service contract changes must be tested with
the corresponding Rails consumer.
