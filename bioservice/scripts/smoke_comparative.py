#!/usr/bin/env python
"""Smoke-test the comparative pipeline end to end against synthetic FASTAs.

Runs the same code path the FastAPI handler hits (canonicalise pair, run
minimap2, build cgview-comparative-v1 JSON, validate, write atomically,
write metadata sidecar), but bypasses NCBI by handing the pipeline two
hand-built FASTAs. Leaves the output on disk under `data/comparative_json/`
so you can `cat` / `jq` the result.

Usage:
    PATH=/opt/anaconda3/envs/euglid/bin:$PATH \
      /opt/anaconda3/envs/euglid/bin/python script/smoke_comparative.py
"""
from __future__ import annotations

import json
import random
import sys
from pathlib import Path

# Make sibling modules importable when run as a script.
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from pipelines import comparative  # noqa: E402
from services import ComparativeJson as cj  # noqa: E402


TARGET_ACC = "GCA_000000001.1"
QUERY_ACC  = "GCA_000000002.1"


def random_seq(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def write_fasta(path: Path, records: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        for name, seq in records.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def make_synthetic_pair():
    """Two tiny synthetic genomes that share homology + an inversion."""
    target_chr1 = random_seq(20_000, seed=1)
    target_chr2 = random_seq(15_000, seed=2)

    # Query chr1: target with ~1% SNPs sprinkled in.
    rng = random.Random(99)
    q1 = list(target_chr1)
    for _ in range(200):
        i = rng.randrange(len(q1))
        q1[i] = rng.choice([b for b in "ACGT" if b != q1[i]])
    query_chr1 = "".join(q1)

    # Query chr2: reverse-complement of target's chr2 to exercise the '-' strand path.
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    query_chr2 = "".join(comp[b] for b in target_chr2[::-1])

    return (
        {"chr1": target_chr1, "chr2": target_chr2},
        {"chr1": query_chr1,  "chr2": query_chr2},
    )


def fake_download(target_records, query_records):
    """Drop the synthetic FASTAs where the pipeline expects NCBI to have downloaded them."""
    def _impl(accession: str, work_dir: str) -> None:
        dest = Path(work_dir) / "ncbi_dataset" / "data" / accession
        dest.mkdir(parents=True, exist_ok=True)
        fasta = dest / f"{accession}_synthetic_genomic.fna"
        records = target_records if accession == TARGET_ACC else query_records
        write_fasta(fasta, records)
    return _impl


def main() -> int:
    target_records, query_records = make_synthetic_pair()

    # Monkey-patch NCBI calls so we never hit the network.
    comparative.downloadGenomeDataset = fake_download(target_records, query_records)
    comparative._fetch_assembly_metadata = lambda acc: {
        "id": acc, "name": acc, "taxon": "Synthetica"
    }
    # run() also fetches the assembled-molecule name map from NCBI; mock it so the
    # synthetic contigs (chr1/chr2) are kept and renamed to themselves.
    comparative.fetchChromosomeAccessionMap = lambda acc: {"chr1": "chr1", "chr2": "chr2"}

    print(f"Running comparative pipeline: {TARGET_ACC} vs {QUERY_ACC}")
    print(f"Cache dir: {comparative.COMPARATIVE_JSON_DIR}")

    result = comparative.run(
        TARGET_ACC, QUERY_ACC,
        force_rebuild=True,  # so a previous smoke run doesn't short-circuit us
        pipeline_parameters={"min_alignment_length_for_json": 100},
    )

    print()
    print(f"  cache_key:     {result.cache_key}")
    print(f"  cached:        {result.cached}")
    print(f"  duration:      {result.duration_seconds:.2f}s")
    print(f"  alignments:    {result.alignment_count}")
    print(f"  json:          {result.json_path}")
    print(f"  metadata:      {result.metadata_path}")
    print(f"  json size:     {result.json_path.stat().st_size:,} bytes")
    print()

    # Print a sample so you can eyeball that coordinates, strand, and pident look sane.
    payload = json.loads(result.json_path.read_text())
    print("Sample of payload (first 2 alignments):")
    for aln in payload["alignments"][:2]:
        print(f"  {aln}")
    print()
    print(f"Strands observed: {sorted({a['strand'] for a in payload['alignments']})}")
    print(f"LOD levels:       {[lvl['min_length'] for lvl in payload['lod']]}")

    # Quick sanity assertion — same one the integration test runs.
    cj.validate_payload(payload)
    print("\nvalidate_payload: OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
