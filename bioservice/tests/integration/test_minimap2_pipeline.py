"""End-to-end test that exercises real minimap2 on tiny synthetic FASTAs.

We bypass NCBI download by monkey-patching `downloadGenomeDataset` to write a
hand-built FASTA into the path the pipeline expects. The aligner *is* run for
real — this catches PAF coordinate-conversion bugs that unit tests miss.

Skips automatically when minimap2 is not installed.
"""
from __future__ import annotations

import json
import os
import random
import string
from pathlib import Path

import pytest

from pipelines import comparative
from services import ComparativeJson as cj
from tools import minimap2 as mm2


pytestmark = pytest.mark.skipif(
    not mm2.have_minimap2(),
    reason="minimap2 binary not on PATH (install via environment.yaml)",
)


def _random_sequence(length: int, seed: int) -> str:
    """Reproducible random DNA — deterministic per `seed` so two tests on the
    same fixture see the same bases."""
    rng = random.Random(seed)
    alphabet = "ACGT"
    return "".join(rng.choice(alphabet) for _ in range(length))


def _write_fasta(path: Path, records: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in records.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


def _build_synthetic_pair() -> tuple[dict[str, str], dict[str, str]]:
    """Two tiny synthetic genomes that share substantial homology.

    Target = 20 kb + 15 kb across two chromosomes. Query = same backbone with
    a few SNPs sprinkled in plus a reverse-complemented chunk on the second
    chromosome to exercise the strand handling.
    """
    target_chr1 = _random_sequence(20_000, seed=1)
    target_chr2 = _random_sequence(15_000, seed=2)

    # Query chr1: identical except 1% of bases mutated.
    query_chr1_list = list(target_chr1)
    rng = random.Random(99)
    for _ in range(200):
        i = rng.randrange(len(query_chr1_list))
        query_chr1_list[i] = rng.choice([b for b in "ACGT" if b != query_chr1_list[i]])
    query_chr1 = "".join(query_chr1_list)

    # Query chr2: reverse-complement of the target's chr2 to force a `-` strand
    # alignment in the PAF output.
    complement = {"A": "T", "T": "A", "C": "G", "G": "C"}
    query_chr2 = "".join(complement[b] for b in target_chr2[::-1])

    target = {"chr1": target_chr1, "chr2": target_chr2}
    query  = {"chr1": query_chr1,  "chr2": query_chr2}
    return target, query


@pytest.fixture
def isolated_pipeline(tmp_path, monkeypatch):
    json_dir = tmp_path / "comparative_json"
    jobs_dir = tmp_path / "comparative_jobs"
    json_dir.mkdir(parents=True)
    jobs_dir.mkdir(parents=True)
    monkeypatch.setattr(comparative, "COMPARATIVE_JSON_DIR", json_dir)
    monkeypatch.setattr(comparative, "COMPARATIVE_JOBS_DIR", jobs_dir)

    # Skip NCBI: drop pre-built FASTAs into the spot the pipeline looks for.
    target_records, query_records = _build_synthetic_pair()

    def fake_download(accession: str, work_dir: str) -> None:
        dest = Path(work_dir) / "ncbi_dataset" / "data" / accession
        dest.mkdir(parents=True, exist_ok=True)
        fasta = dest / f"{accession}_synthetic_genomic.fna"
        records = target_records if accession.startswith("GCA_000000001") else query_records
        _write_fasta(fasta, records)

    monkeypatch.setattr(comparative, "downloadGenomeDataset", fake_download)
    # Bypass NCBI summary fetches.
    monkeypatch.setattr(
        comparative, "_fetch_assembly_metadata",
        lambda acc: {"id": acc, "name": acc, "taxon": "synthetic"},
    )
    # comparative.run() also fetches the assembled-molecule name map from NCBI
    # (fetchChromosomeAccessionMap -> `datasets summary --report sequence`), which
    # would hit the network with the placeholder accessions. Mock it so the
    # synthetic contigs (chr1/chr2) are kept and renamed to themselves.
    monkeypatch.setattr(
        comparative, "fetchChromosomeAccessionMap",
        lambda acc: {"chr1": "chr1", "chr2": "chr2"},
    )
    return json_dir


class TestEndToEnd:
    def test_pipeline_produces_valid_json_with_real_minimap2(
        self, isolated_pipeline,
    ):
        result = comparative.run(
            "GCA_000000001.1", "GCA_000000002.1",
            pipeline_parameters={"min_alignment_length_for_json": 100},
        )
        assert result.cached is False
        assert result.json_path.exists()
        assert result.alignment_count > 0

        with result.json_path.open() as fh:
            payload = json.load(fh)

        assert payload["format"] == "cgview-comparative-v1"
        assert payload["cache_key"] == result.cache_key
        assert payload["source_accessions"]["canonical"] == ["GCA_000000001.1", "GCA_000000002.1"]
        # Validation passes against the live JSON shape too.
        cj.validate_payload(payload)

        # We expect at least one '+' strand alignment from the SNP-perturbed
        # chr1 and at least one '-' alignment from the reverse-complemented
        # chr2.
        strands = {a["strand"] for a in payload["alignments"]}
        assert "+" in strands
        assert "-" in strands

        # All coordinates must be 1-based inclusive and inside chromosome bounds.
        chrom_lengths = {c["name"]: c["length"] for c in payload["target"]["chromosomes"]}
        for aln in payload["alignments"]:
            t = aln["target"]
            assert 1 <= t["start"] <= t["end"] <= chrom_lengths[t["chr"]]

    def test_second_run_hits_cache(self, isolated_pipeline):
        first = comparative.run(
            "GCA_000000001.1", "GCA_000000002.1",
            pipeline_parameters={"min_alignment_length_for_json": 100},
        )
        assert first.cached is False
        second = comparative.run(
            "GCA_000000001.1", "GCA_000000002.1",
        )
        assert second.cached is True
        assert second.cache_key == first.cache_key

    def test_reverse_order_hits_same_cache(self, isolated_pipeline):
        first = comparative.run(
            "GCA_000000001.1", "GCA_000000002.1",
            pipeline_parameters={"min_alignment_length_for_json": 100},
        )
        reversed_call = comparative.run(
            "GCA_000000002.1", "GCA_000000001.1",
        )
        assert reversed_call.cached is True
        assert reversed_call.cache_key == first.cache_key
