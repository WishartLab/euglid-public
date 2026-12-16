"""cigar_arrays, and the array-speed aligned_runs and gene projection, against
the walks they replaced.

The reference implementations below are the per-operation code as it was:
iter_segments one operation at a time, aligned_runs merging runs as it walked,
and _project walking a list of segments for each gene and CDS segment. Random
alignments in both orientations must give identical segments, runs, tallies,
large indels and projected genes, and malformed CIGARs the same errors.
"""
from bisect import bisect_right
from collections import Counter
import random

import pytest

from services.assembly_report import aligned_runs
from services.submission_genes import POLICY, _GENE_FIELDS, _Walk, _project, cigar_arrays, iter_segments
from tools.minimap2 import PafRecord


def walked_runs(record, large_indels=None, min_indel=None, tally=None):
    target, query = [], []
    forward = record.strand == "+"
    for t0, t1, q0, q1, op in iter_segments(record):
        if tally is not None:
            tally[op] += max(t1 - t0, abs(q1 - q0))
            if op in ("I", "D"):
                tally[f"{op} events"] += 1
        if op not in ("=", "X"):
            if large_indels is not None and max(t1 - t0, abs(q1 - q0)) >= min_indel:
                large_indels.append((record, op, t0, t1, q0, q1))
            continue
        lo, hi = (q0, q1) if forward else (q1, q0)
        if target and target[-1][1] == t0:
            target[-1][1] = t1
        else:
            target.append([t0, t1])
        if query and forward and query[-1][1] == lo:
            query[-1][1] = hi
        elif query and not forward and query[-1][0] == hi:
            query[-1][0] = lo
        else:
            query.append([lo, hi])
    return target, query


def random_record(rng, strand):
    ops = []
    for _ in range(rng.randint(1, 60)):
        op = rng.choices("=XID", weights=(6, 2, 1, 1))[0]
        size = rng.choice((1, 2, 3, rng.randint(1, 50), rng.randint(1, 5000)))
        ops.append((size, op))
    cigar = "".join(f"{size}{op}" for size, op in ops)
    t_len = sum(size for size, op in ops if op != "I")
    q_len = sum(size for size, op in ops if op != "D")
    t_start, q_start = rng.randint(1, 1000), rng.randint(1, 1000)
    return PafRecord(query_name="q", query_length=q_start + q_len + 10, query_start=q_start,
                     query_end=q_start + q_len - 1, strand=strand, target_name="t",
                     target_length=t_start + t_len + 10, target_start=t_start, target_end=t_start + t_len - 1,
                     matches=0, block_length=1, mapq=60, cigar=cigar, alignment_type="P")


@pytest.mark.parametrize("strand", ["+", "-"])
def test_arrays_runs_tallies_and_indels_match_the_walk(strand):
    rng = random.Random(f"cigar-{strand}")
    for _ in range(2000):
        record = random_record(rng, strand)
        assert [column.tolist() for column in cigar_arrays(record)[:4]] == \
            [list(column) for column in zip(*iter_segments(record))][:4]
        min_indel = rng.choice((1, 3, 50))
        mine_indels, walked_indels = [], []
        mine_tally, walked_tally = Counter(), Counter()
        assert aligned_runs(record, mine_indels, min_indel, mine_tally) == \
            walked_runs(record, walked_indels, min_indel, walked_tally)
        assert mine_indels == walked_indels
        assert mine_tally == walked_tally
        # The values reach JSON reports: plain ints, never numpy scalars.
        target, query = aligned_runs(record)
        assert all(type(v) is int for run in target + query for v in run)
        assert all(type(v) is int for indel in mine_indels for v in indel[2:])


@pytest.mark.parametrize("cigar", [
    "", "10", "=10", "10=5", "0=10=", "01=", "10=Z5=", "10M", "10=\n", "１0=", "10= 5=", "5=5S", "10==",
])
def test_malformed_cigars_fail_exactly_as_before(cigar):
    record = PafRecord(query_name="q", query_length=100, query_start=1, query_end=10, strand="+",
                       target_name="t", target_length=100, target_start=1, target_end=10,
                       matches=10, block_length=10, mapq=60, cigar=cigar, alignment_type="P")
    with pytest.raises(ValueError) as walked:
        list(iter_segments(record))
    with pytest.raises(ValueError) as arrays:
        cigar_arrays(record)
    assert str(arrays.value) == str(walked.value)


def test_endpoint_disagreement_is_reported_as_before():
    record = PafRecord(query_name="q", query_length=100, query_start=1, query_end=10, strand="-",
                       target_name="t", target_length=100, target_start=1, target_end=11,
                       matches=10, block_length=10, mapq=60, cigar="10=", alignment_type="P")
    with pytest.raises(ValueError, match="CIGAR coordinates disagree with alignment endpoints"):
        cigar_arrays(record)



def walked_span(lo, hi, record, segments, ends):
    covered = matches = columns = 0
    bounds = []
    i = bisect_right(ends, lo)
    direction = 1 if record.strand == "+" else -1
    while i < len(segments):
        t0, t1, q0, q1, op = segments[i]
        if t0 >= hi:
            break
        i += 1
        if op == "I":
            if lo < t0 < hi:
                columns += abs(q1 - q0)
            continue
        left, right = max(lo, t0), min(hi, t1)
        length = right - left
        if length <= 0:
            continue
        columns += length
        if op == "D":
            continue
        covered += length
        matches += length if op == "=" else 0
        bounds.extend((q0 + direction * (left - t0), q0 + direction * (right - t0)))
    if not bounds:
        return None
    return covered / (hi - lo), matches / columns if columns else 0, min(bounds) + 1, max(bounds)


def walked_project(gene, record):
    segments = list(iter_segments(record))
    ends = [segment[1] for segment in segments]
    lo, hi = gene["start"] - 1, gene["stop"]
    span = walked_span(lo, hi, record, segments, ends)
    if span is None:
        return None
    coverage, identity, start, stop = span
    if coverage < POLICY["min_coverage"] or identity < POLICY["min_identity"]:
        return None
    if (stop - start + 1) / (hi - lo) > POLICY["max_span_ratio"]:
        return None
    projected = {
        "reference_id": gene["id"], **{field: gene.get(field) for field in _GENE_FIELDS},
        "contig": record.query_name, "start": start, "stop": stop,
        "strand": gene["strand"] * (1 if record.strand == "+" else -1),
        "reference_contig": gene["contig"], "reference_start": gene["start"],
        "reference_stop": gene["stop"], "reference_strand": gene["strand"],
        "coverage": round(coverage, 4), "identity": round(identity, 4), "mapq": record.mapq,
        "transl_table": gene.get("transl_table", 1),
    }
    if gene.get("cds"):
        placed, missing, clipped, local_indels = [], 0, False, []
        for seg_start, seg_stop in gene["cds"]:
            clipped |= seg_start < record.target_start or seg_stop > record.target_end
            for segment_index in range(bisect_right(ends, seg_start - 1), len(segments)):
                t0, t1, q0, q1, op = segments[segment_index]
                if t0 >= seg_stop:
                    break
                if op == "I" and seg_start - 1 < t0 < seg_stop:
                    size = abs(q1 - q0)
                elif op == "D":
                    size = max(0, min(t1, seg_stop) - max(t0, seg_start - 1))
                else:
                    continue
                if size:
                    local_indels.append({"operation": op, "length": size,
                        "reference_start_0": max(t0, seg_start - 1), "frame_disrupting": size % 3 != 0})
            seg = walked_span(seg_start - 1, seg_stop, record, segments, ends)
            if seg is None:
                missing += 1
            else:
                placed.append([seg[2], seg[3]])
        projected["cds"] = {
            "source": "reference_model", "segments": sorted(placed), "missing_segments": missing,
            "reference_segments": gene["cds"], "incomplete": clipped, "local_indels": local_indels,
            "reference_length": sum(stop - start + 1 for start, stop in gene["cds"]),
        }
    return projected


def random_gene(rng, record):
    # Genes inside, overlapping or beyond the alignment, with CDS segments in them.
    start = rng.randint(max(1, record.target_start - 50), record.target_end + 20)
    stop = start + rng.randint(0, 400)
    gene = {"id": rng.randint(1, 10**6), "contig": "t", "start": start, "stop": stop,
            "strand": rng.choice((1, -1)), "name": "g", "type": "protein-coding"}
    if rng.random() < 0.7:
        cuts = sorted(rng.sample(range(start, stop + 1), k=min(stop - start + 1, 2 * rng.randint(1, 4))))
        cds = [[cuts[k], cuts[k + 1]] for k in range(0, len(cuts) - 1, 2)]
        if cds:
            gene["cds"] = cds
    return gene


@pytest.mark.parametrize("strand", ["+", "-"])
def test_gene_projection_matches_the_walk(strand):
    rng = random.Random(f"genes-{strand}")
    projected = 0
    for _ in range(600):
        # Mostly matches, so many genes pass the coverage and identity policy.
        record = random_record(rng, strand)
        walk = _Walk(record)
        for _ in range(15):
            gene = random_gene(rng, record)
            got, expected = _project(gene, record, walk), walked_project(gene, record)
            assert got == expected
            projected += got is not None
            if got and "cds" in got:
                assert all(type(v) is int for indel in got["cds"]["local_indels"]
                           for v in (indel["length"], indel["reference_start_0"]))
    assert projected > 500  # the comparison exercised real placements, not only rejections
