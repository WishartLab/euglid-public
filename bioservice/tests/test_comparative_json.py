"""Unit tests for the pure-Python ComparativeJson helpers.

These cover the parts of Prompt 1 that the tests checklist calls out:
accession canonicalisation, cache-key generation, PAF parsing including
0-based half-open → 1-based inclusive coordinate conversion, strand
handling, and JSON schema validation. The integration test in
`tests/integration/test_minimap2_pipeline.py` exercises the rest via a
real minimap2 run.
"""
from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from services import ComparativeJson as cj
from tools import minimap2 as mm2


# ---------------------------------------------------------------------------
# Accession canonicalisation + cache key
# ---------------------------------------------------------------------------

class TestCanonicalisation:
    def test_canonicalise_sorts_pair_lexicographically(self):
        a, b = cj.canonicalize_pair("GCA_000001405.15", "GCA_028858775.2")
        assert (a, b) == ("GCA_000001405.15", "GCA_028858775.2")

    def test_reverse_order_yields_same_canonical_pair(self):
        forward = cj.canonicalize_pair("GCA_000001405.15", "GCA_028858775.2")
        reverse = cj.canonicalize_pair("GCA_028858775.2", "GCA_000001405.15")
        assert forward == reverse

    def test_lowercase_prefix_is_normalised(self):
        forward = cj.canonicalize_pair("gca_000001405.15", "GCA_028858775.2")
        assert forward == ("GCA_000001405.15", "GCA_028858775.2")

    def test_whitespace_is_stripped(self):
        forward = cj.canonicalize_pair("  GCA_000001405.15  ", "GCA_028858775.2\n")
        assert forward == ("GCA_000001405.15", "GCA_028858775.2")

    def test_invalid_accession_raises(self):
        with pytest.raises(ValueError, match="Invalid accession"):
            cj.canonicalize_pair("nope", "GCA_028858775.2")

    def test_self_compare_rejected_by_default(self):
        with pytest.raises(ValueError, match="Self-comparison"):
            cj.canonicalize_pair("GCA_000001405.15", "GCA_000001405.15")

    def test_self_compare_allowed_with_flag(self):
        pair = cj.canonicalize_pair(
            "GCA_000001405.15", "GCA_000001405.15", allow_self_compare=True,
        )
        assert pair == ("GCA_000001405.15", "GCA_000001405.15")


class TestCacheKey:
    def test_cache_key_format(self):
        key = cj.cache_key_for("GCA_000001405.15", "GCA_028858775.2")
        assert key == "GCA_000001405.15__vs__GCA_028858775.2"

    def test_cache_key_is_stable_for_reverse_pairs(self):
        a, b = cj.canonicalize_pair("GCA_028858775.2", "GCA_000001405.15")
        assert cj.cache_key_for(a, b) == "GCA_000001405.15__vs__GCA_028858775.2"


# ---------------------------------------------------------------------------
# PAF parsing + 0-based → 1-based conversion
# ---------------------------------------------------------------------------

# Two minimal PAF rows. Column layout:
#   qname qlen qstart qend strand tname tlen tstart tend matches blocklen mapq
_PAF_PLUS  = "qchr1\t1000\t0\t100\t+\ttchr1\t2000\t500\t600\t95\t100\t60"
_PAF_MINUS = "qchrX\t800\t50\t150\t-\ttchrX\t900\t200\t300\t90\t100\t60"


class TestPafParsing:
    def test_zero_based_half_open_to_one_based_inclusive(self):
        records = list(mm2.parse_paf_lines([_PAF_PLUS]))
        assert len(records) == 1
        r = records[0]
        # PAF: qstart=0, qend=100 (0-based half-open) → 1-based inclusive [1, 100]
        assert r.query_start == 1
        assert r.query_end == 100
        # PAF: tstart=500, tend=600 → 1-based inclusive [501, 600]
        assert r.target_start == 501
        assert r.target_end == 600

    def test_strand_preserved(self):
        plus  = next(mm2.parse_paf_lines([_PAF_PLUS]))
        minus = next(mm2.parse_paf_lines([_PAF_MINUS]))
        assert plus.strand == "+"
        assert minus.strand == "-"

    def test_pident_from_matches_over_block_length(self):
        r = next(mm2.parse_paf_lines([_PAF_PLUS]))
        # 95 / 100 = 95.0
        assert r.pident == pytest.approx(95.0)

    def test_zero_block_length_yields_zero_pident(self):
        bad = "q\t10\t0\t5\t+\tt\t10\t0\t5\t0\t0\t60"
        r = next(mm2.parse_paf_lines([bad]))
        assert r.pident == 0.0

    def test_malformed_rows_are_skipped(self):
        out = list(mm2.parse_paf_lines([
            "",                                # blank line
            "# comment line",                  # comment
            "too\tshort",                       # < 12 columns
            "q\t10\t0\t5\tX\tt\t10\t0\t5\t5\t5\t60",  # invalid strand
            _PAF_PLUS,                          # the only valid row
        ]))
        assert len(out) == 1
        assert out[0].strand == "+"

    def test_non_numeric_column_is_skipped_not_raised(self):
        bad = "q\tNOT_AN_INT\t0\t100\t+\tt\t2000\t500\t600\t95\t100\t60"
        out = list(mm2.parse_paf_lines([bad, _PAF_PLUS]))
        assert len(out) == 1


# ---------------------------------------------------------------------------
# Alignment construction (filtering + target_first flip)
# ---------------------------------------------------------------------------

def _records():
    return [
        mm2.PafRecord(
            query_name="qchr1", query_length=1000,
            query_start=1, query_end=100, strand="+",
            target_name="tchr1", target_length=2000,
            target_start=501, target_end=600,
            matches=95, block_length=100, mapq=60,
        ),
        mm2.PafRecord(
            query_name="qchrX", query_length=800,
            query_start=51, query_end=150, strand="-",
            target_name="tchrX", target_length=900,
            target_start=201, target_end=300,
            matches=90, block_length=100, mapq=60,
        ),
    ]


class TestBuildAlignments:
    def test_target_first_keeps_paf_columns(self):
        alns = cj.build_alignments(_records(), target_first=True)
        assert alns[0]["target"]["chr"] == "tchr1"
        assert alns[0]["query"]["chr"] == "qchr1"

    def test_target_first_false_swaps_target_and_query(self):
        alns = cj.build_alignments(_records(), target_first=False)
        # When canonical order doesn't match minimap2 invocation order, the
        # caller flips this and we expect chromosome labels to swap.
        assert alns[0]["target"]["chr"] == "qchr1"
        assert alns[0]["query"]["chr"] == "tchr1"

    def test_min_length_filter(self):
        alns = cj.build_alignments(_records(), target_first=True, min_length=150)
        # Both alignments are exactly 100 bp on target — drop them.
        assert alns == []

    def test_min_identity_filter(self):
        alns = cj.build_alignments(
            _records(), target_first=True, min_identity=93.0,
        )
        # Only the 95% identity record survives.
        assert len(alns) == 1
        assert alns[0]["target"]["chr"] == "tchr1"

    def test_strand_propagates_into_alignment_dict(self):
        alns = cj.build_alignments(_records(), target_first=True)
        assert alns[0]["strand"] == "+"
        assert alns[1]["strand"] == "-"


# ---------------------------------------------------------------------------
# Schema validation
# ---------------------------------------------------------------------------

def _minimal_payload(**overrides):
    canon = ("GCA_000001405.15", "GCA_028858775.2")
    payload = cj.build_comparative_json(
        canonical_pair=canon,
        requested_pair=canon,
        target_genome={
            "id": canon[0], "name": "T",
            "chromosomes": [{"name": "chr1", "length": 1000}],
        },
        query_genome={
            "id": canon[1], "name": "Q",
            "chromosomes": [{"name": "chr1", "length": 1000}],
        },
        alignments=[{
            "id": "a0",
            "target": {"chr": "chr1", "start": 1,   "end": 100},
            "query":  {"chr": "chr1", "start": 200, "end": 300},
            "strand": "+", "pident": 95.0, "length": 100, "score": 95,
        }],
        lod=[],
        pipeline_parameters={},
        generator_version="test",
    )
    for k, v in overrides.items():
        payload[k] = v
    return payload


class TestValidatePayload:
    def test_valid_payload_passes(self):
        cj.validate_payload(_minimal_payload())

    def test_unknown_chromosome_in_alignment_raises(self):
        bad = _minimal_payload()
        bad["alignments"][0]["target"]["chr"] = "chrXYZ"
        with pytest.raises(ValueError, match="not in genome"):
            cj.validate_payload(bad)

    def test_coords_out_of_range_raise(self):
        bad = _minimal_payload()
        bad["alignments"][0]["target"]["end"] = 999_999_999
        with pytest.raises(ValueError, match="exceeds chromosome length"):
            cj.validate_payload(bad)

    def test_start_after_end_raises(self):
        bad = _minimal_payload()
        bad["alignments"][0]["target"]["start"] = 500
        bad["alignments"][0]["target"]["end"]   = 100
        with pytest.raises(ValueError, match="start .* > end"):
            cj.validate_payload(bad)

    def test_bad_strand_raises(self):
        bad = _minimal_payload()
        bad["alignments"][0]["strand"] = "?"
        with pytest.raises(ValueError, match="strand"):
            cj.validate_payload(bad)


# ---------------------------------------------------------------------------
# atomic_write_json
# ---------------------------------------------------------------------------

class TestAtomicWrite:
    def test_writes_and_reads_back(self, tmp_path):
        path = tmp_path / "out.json"
        cj.atomic_write_json(path, {"k": "v"})
        assert path.exists()
        assert json.loads(path.read_text()) == {"k": "v"}

    def test_no_tmp_file_left_behind_on_success(self, tmp_path):
        path = tmp_path / "out.json"
        cj.atomic_write_json(path, {"k": 1})
        leftovers = [p.name for p in tmp_path.iterdir() if p.name.endswith(".tmp")]
        assert leftovers == []


# ---------------------------------------------------------------------------
# LOD aggregation
# ---------------------------------------------------------------------------

class TestBuildLod:
    def test_empty_alignments_returns_empty_lod(self):
        assert cj.build_lod([]) == []

    def test_long_collinear_run_collapses_into_one_block(self):
        # Three adjacent collinear alignments on (chr1, chr1, +) totalling > 10 Mb.
        alns = []
        cursor_t = 1
        cursor_q = 1
        for i in range(3):
            length = 4_000_000
            alns.append({
                "id": f"a{i}",
                "target": {"chr": "chr1", "start": cursor_t, "end": cursor_t + length - 1},
                "query":  {"chr": "chr1", "start": cursor_q, "end": cursor_q + length - 1},
                "strand": "+", "pident": 99.0,
                "length": length, "score": length,
            })
            cursor_t += length
            cursor_q += length
        levels = cj.build_lod(alns, thresholds=(10_000_000,))
        assert len(levels) == 1
        blocks = levels[0]["blocks"]
        assert len(blocks) == 1
        assert blocks[0]["member_count"] == 3
        assert blocks[0]["length"] >= 10_000_000
