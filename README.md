# EUGLID backend

[EUGLID](https://euglid.ca) is a web server for eukaryotic genomes. It annotates an
assembled genome by comparing it with its closest reference genome, and it annotates and
interprets variant files (VCF) from humans and from other eukaryotes.

This repository holds the code that runs on the server. The web pages themselves (the React
front end, page templates and images) and the deployment configuration are not part of it.

## What is here

EUGLID is two services that share a data directory:

| Service | Where | What it does |
|---|---|---|
| Rails 8 application | `app/`, `lib/`, `config/`, `db/` | The JSON API, the database, background jobs, and variant filtering, ranking and classification |
| Bioservice (FastAPI, Python) | `bioservice/` | Runs the bioinformatics tools, writes result files, and reports back to Rails |

Where to start reading:

| Topic | Code |
|---|---|
| Choosing a reference and comparing a genome with it | `bioservice/pipelines/`, `app/services/reference_selection.rb` |
| Reading and normalizing VCF files | `app/sidekiq/variant_ingest_job.rb`, `bioservice/tools/` |
| Variant annotation sources | `bioservice/variants/sources/` |
| Variants in other eukaryotes (SnpEff) | `app/sidekiq/eukaryote_vcf_job.rb` |
| Proposed ACMG criteria and their combination | `app/services/acmg_evidence.rb`, `app/services/acmg_combiner.rb` |
| Accuracy benchmarks | `bioservice/benchmarks/` |
| Data sources, with versions and citations | `config/data_sources.yml` |

Comments in the code sometimes refer to a file in `docs/`, or to paths under `euglid/`. Those
belong to the development repository and are not included here.

## Running it

You need Ruby 3.4.1, PostgreSQL 14 or later, Redis, and conda. Case reports also need
Node.js 22.7 or later.

```bash
bundle install
cp .env.example .env          # then set BIO_SERVICE_SECRET
bin/rails db:create db:schema:load
bin/rails server              # the JSON API, under /api
bundle exec sidekiq           # background jobs

cd bioservice
conda env create -f environment.yaml
conda activate euglid
python main.py
```

Only the API works from this repository: the pages need the front end, and the specs that
open a page are not included. The reference genomes
and annotation catalogues are not included either. `.env.example` describes where each one is
expected, and `bundle exec rake -T` lists the tasks that build them.

Tests:

```bash
bundle exec rspec
cd bioservice && pytest
```

## How this repository is updated

It is a copy. Development happens in the lab's main repository, and each change there that touches
the backend is published here automatically. A commit's `Source-Commit` line names the
commit it came from. Changes made directly in this repository are overwritten by the next
update, so please contact the [Wishart Lab](https://euglid.ca/contact) about fixes rather
than opening a pull request.

## Licence

MIT, see [LICENSE](LICENSE). The reference data and the tools EUGLID runs have their own terms,
listed at [euglid.ca/citations](https://euglid.ca/citations). EUGLID's variant results are for
research use and are not a clinical interpretation.
