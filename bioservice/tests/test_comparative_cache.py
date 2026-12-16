"""Tests for the comparative-pipeline cache short-circuit.

These never invoke minimap2 — they pre-populate the on-disk cache and then
hit `lookup_cached()` / `run()` to confirm the fast path returns immediately
without touching NCBI Datasets or the aligner. Integration coverage of the
slow path lives in `tests/integration/test_minimap2_pipeline.py`.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from pipelines import comparative
from services import ComparativeJson as cj


@pytest.fixture
def isolated_cache(tmp_path, monkeypatch):
    """Redirect both the public cache and the temp-work dir into tmp_path."""
    json_dir = tmp_path / "comparative_json"
    jobs_dir = tmp_path / "comparative_jobs"
    json_dir.mkdir(parents=True)
    jobs_dir.mkdir(parents=True)
    monkeypatch.setattr(comparative, "COMPARATIVE_JSON_DIR", json_dir)
    monkeypatch.setattr(comparative, "COMPARATIVE_JOBS_DIR", jobs_dir)
    return json_dir


def _write_fake_cache(cache_dir: Path, canon_a: str, canon_b: str,
                       *, alignment_count: int = 5) -> Path:
    key = cj.cache_key_for(canon_a, canon_b)
    payload = cj.build_comparative_json(
        canonical_pair=(canon_a, canon_b),
        requested_pair=(canon_a, canon_b),
        target_genome={"id": canon_a, "name": canon_a,
                       "chromosomes": [{"name": "chr1", "length": 1000}]},
        query_genome={"id": canon_b, "name": canon_b,
                      "chromosomes": [{"name": "chr1", "length": 1000}]},
        alignments=[{
            "id": f"a{i}",
            "target": {"chr": "chr1", "start": 1+i*10, "end": 10+i*10},
            "query":  {"chr": "chr1", "start": 1+i*10, "end": 10+i*10},
            "strand": "+", "pident": 99.0, "length": 10, "score": 10,
        } for i in range(alignment_count)],
    )
    cj.validate_payload(payload)
    json_path = cache_dir / f"{key}.json"
    cj.atomic_write_json(json_path, payload)
    cj.atomic_write_json(cache_dir / f"{key}.metadata.json", {"cache_key": key})
    return json_path


class TestLookupCached:
    def test_returns_none_when_no_cache(self, isolated_cache):
        result = comparative.lookup_cached(
            "GCA_000001405.15", "GCA_028858775.2",
        )
        assert result is None

    def test_finds_cached_pair(self, isolated_cache):
        _write_fake_cache(isolated_cache, "GCA_000001405.15", "GCA_028858775.2")
        result = comparative.lookup_cached(
            "GCA_000001405.15", "GCA_028858775.2",
        )
        assert result is not None
        assert result.cache_key == "GCA_000001405.15__vs__GCA_028858775.2"
        assert result.json_path.exists()

    def test_ignores_partial_cache_without_metadata(self, isolated_cache):
        json_path = _write_fake_cache(
            isolated_cache, "GCA_000001405.15", "GCA_028858775.2",
        )
        json_path.with_name(json_path.name.replace(".json", ".metadata.json")).unlink()

        result = comparative.lookup_cached(
            "GCA_000001405.15", "GCA_028858775.2",
        )

        assert result is None

    def test_reverse_order_finds_same_cache(self, isolated_cache):
        _write_fake_cache(isolated_cache, "GCA_000001405.15", "GCA_028858775.2")
        result = comparative.lookup_cached(
            "GCA_028858775.2", "GCA_000001405.15",
        )
        assert result is not None
        assert result.cache_key == "GCA_000001405.15__vs__GCA_028858775.2"

    def test_invalid_accession_raises(self, isolated_cache):
        with pytest.raises(ValueError):
            comparative.lookup_cached("nope", "GCA_028858775.2")


class TestRunReturnsCached:
    def test_run_returns_cached_result_without_running_minimap2(
        self, isolated_cache, monkeypatch,
    ):
        """If JSON is already on disk and `force_rebuild=False`, `run()` must
        never reach the aligner. We make the aligner blow up if called."""
        def boom(*a, **kw):
            raise AssertionError("minimap2 must not run on a cache hit")
        monkeypatch.setattr(comparative, "run_minimap2", boom)
        monkeypatch.setattr(comparative, "downloadGenomeDataset", boom)
        # Pretend minimap2 is installed so the binary-missing check passes.
        monkeypatch.setattr(comparative, "have_minimap2", lambda: True)

        _write_fake_cache(isolated_cache, "GCA_000001405.15", "GCA_028858775.2",
                           alignment_count=7)

        result = comparative.run(
            "GCA_028858775.2", "GCA_000001405.15",  # reverse order on purpose
        )
        assert result.cached is True
        assert result.cache_key == "GCA_000001405.15__vs__GCA_028858775.2"
        assert result.alignment_count == 7
        # canonical order in the response matches the cache, not the request
        assert result.canonical == ("GCA_000001405.15", "GCA_028858775.2")
        assert result.requested == ("GCA_028858775.2", "GCA_000001405.15")
