"""Assert GenomicContextSource resolves BED intervals against VCF positions.

Three real slices of the UCSC tracks at the start of chr1, which is dense enough
to carry every case that matters: a satellite repeat abutting a simple repeat,
overlapping tandem repeats, and a segmental duplication spanning all of them.

The whole source is coordinate arithmetic between two conventions, so that is
what these test. BED is 0-based half-open and a VCF position is 1-based, and an
off-by-one here does not raise — it silently reports the wrong answer for every
variant at an interval boundary, which is precisely where indels cluster.
"""
from __future__ import annotations

import random

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.catalogs import SourceStatus  # noqa: E402
from variants.sources.genomic_context import (  # noqa: E402
    GenomicContextSource,
    _overlaps,
)

FIXTURES = Path(__file__).parent / "fixtures"
TRACKS = ("repeatmasker", "segmental_duplication", "simple_repeat")

pytestmark = pytest.mark.skipif(
    not (shutil.which("bgzip") and shutil.which("tabix")),
    reason="needs htslib bgzip/tabix",
)


class _Catalogs:
    def __init__(self, directory, tracks=TRACKS):
        self._directory = directory
        self._tracks = set(tracks)

    def report(self):
        return [SourceStatus("genomic_context", True, f"{len(self._tracks)} tracks")]

    def context_path(self, track):
        return self._directory / f"{track}.bed.bgz" if track in self._tracks else None


def _build(directory, tracks=TRACKS):
    """bgzip writes `.bed.gz`; the real catalogs are named `.bed.bgz`, which is
    the name Catalogs#context_path resolves, so the fixture takes that name too."""
    for track in tracks:
        plain = directory / f"{track}.bed"
        plain.write_bytes((FIXTURES / f"context_{track}.bed").read_bytes())
        subprocess.run(["bgzip", "-f", str(plain)], check=True)
        packed = directory / f"{track}.bed.bgz"
        (directory / f"{track}.bed.gz").rename(packed)
        subprocess.run(["tabix", "-p", "bed", "-f", str(packed)], check=True)
    return directory


@pytest.fixture(scope="module")
def source(tmp_path_factory):
    return GenomicContextSource(_Catalogs(_build(tmp_path_factory.mktemp("ctx"))), workers=2)


def locus(key, pos, ref="A", alt="G", chrom="chr1"):
    return {"key": key, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}


def test_fixture_has_the_boundary_this_file_tests():
    """chr1 10001-10468 in BED is 1-based 10002-10468. Without that exact
    interval the off-by-one tests below assert nothing."""
    first = (FIXTURES / "context_repeatmasker.bed").read_text().splitlines()[0].split("\t")

    assert first[1:3] == ["10001", "10468"]
    assert first[4] == "Simple_repeat"


def test_reports_the_repeat_a_position_falls_in(source):
    found = source.annotate([locus(1, 10_100)])

    assert found[1]["in_repeat_masker"] is True
    assert found[1]["repeat_class"] == "Simple_repeat"
    assert found[1]["repeat_name"] == "(TAACCC)n"


def test_reports_all_three_tracks_on_one_locus(source):
    """The tracks run as separate tabix passes and are merged per locus; a merge
    that overwrote instead of updating would leave only the last one."""
    found = source.annotate([locus(1, 10_100)])

    assert found[1]["in_repeat_masker"] is True
    assert found[1]["in_simple_repeat"] is True
    assert found[1]["in_segmental_duplication"] is True
    assert found[1]["segdup_identity"] == pytest.approx(0.982898)


@pytest.mark.parametrize("pos,inside", [
    (10_001, False),   # the BED start itself, which is NOT in the interval
    (10_002, True),    # first base actually covered
    (10_468, True),    # BED end is inclusive in 1-based terms
    (10_469, False),   # the gap between two intervals
    (10_470, True),    # first base of the next interval
])
def test_a_position_is_in_an_interval_only_when_it_really_is(source, pos, inside):
    found = source.annotate([locus(1, pos)])

    assert bool(found.get(1, {}).get("in_repeat_masker")) is inside


# The batch is where the BED conversion actually decides something.
#
# One regions file carries every locus, so tabix returns the union of all the
# intervals any of them touch and the per-locus assignment happens here in
# Python. Alone, a locus in no interval is filtered out by tabix and the
# conversion never runs. Batched with a neighbour that pulls the interval in, a
# start read as 1-based instead of 0-based hands that interval to a locus one
# base outside it — a variant reported as being in a repeat when it is not,
# which is a BP3 the reviewer never earned.
def test_batching_does_not_hand_an_interval_to_the_locus_next_door(source):
    found = source.annotate([locus(1, 10_469), locus(2, 10_600)])

    assert found[2]["repeat_name"] == "TAR1"
    # 10469 does carry a segmental duplication — chr1:10001-19844 spans the whole
    # region — so this asserts on the repeat track alone rather than on absence.
    assert "repeat_name" not in found.get(1, {}), \
        f"10469 sits between two RepeatMasker intervals but got {found[1].get('repeat_name')}"


def test_batching_assigns_each_locus_its_own_interval(source):
    """Two loci in different intervals, one query. Assigning by position rather
    than by taking the first row back is the whole point of the second pass."""
    found = source.annotate([locus(1, 10_100), locus(2, 10_600), locus(3, 11_600)])

    assert found[1]["repeat_name"] == "(TAACCC)n"
    assert found[2]["repeat_name"] == "TAR1"
    assert found[3]["repeat_name"] == "L1MC5a"


def test_the_next_interval_is_reported_at_its_own_boundary(source):
    """10469-11447 is the TAR1 satellite. A one-base shift would report the
    simple repeat here instead, which changes BP3's reason and its class."""
    found = source.annotate([locus(1, 10_600)])

    assert found[1]["repeat_name"] == "TAR1"
    assert found[1]["repeat_class"] == "Satellite"


# A deletion starts outside a repeat and ends inside it. Querying only the start
# position would miss exactly the indels BP3 exists to catch.
def test_a_deletion_spanning_into_a_repeat_is_matched(source):
    spanning = source.annotate([locus(1, 11_500, ref="A" * 10, alt="A")])
    start_only = source.annotate([locus(1, 11_500)])

    assert spanning[1]["repeat_name"] == "L1MC5a"
    assert 1 not in start_only or not start_only[1].get("in_repeat_masker")


def test_low_complexity_is_derived_from_class_not_asserted_per_track(source):
    """A LINE is a repeat but not a low-complexity region; a satellite is both.
    BP3 reads the derived flag, so the distinction has to survive."""
    line = source.annotate([locus(1, 11_600)])          # L1MC5a, LINE
    satellite = source.annotate([locus(1, 10_600)])     # TAR1, Satellite

    assert line[1]["low_complexity_region"] is False
    assert satellite[1]["low_complexity_region"] is True


def test_a_locus_in_no_interval_is_absent_rather_than_false(source):
    """Absence means "looked and found nothing", which the caller distinguishes
    from "never looked". Emitting False for every track on every locus would put
    eleven keys on every allele in the genome."""
    found = source.annotate([locus(1, 10_100), locus(2, 29_999_999)])

    assert set(found) == {1}


def test_contig_naming_is_normalised(source):
    plain = source.annotate([locus(1, 10_100, chrom="1")])
    accession = source.annotate([locus(1, 10_100, chrom="NC_000001.11")])

    assert plain[1]["in_repeat_masker"] is True
    assert accession == plain


def test_a_missing_track_degrades_rather_than_failing(tmp_path):
    """A host with two of three tracks annotates with those two. Refusing to run
    would cost the fields it does have; pretending the missing track found
    nothing would be a lie."""
    directory = _build(tmp_path, tracks=("repeatmasker", "simple_repeat"))
    partial = GenomicContextSource(
        _Catalogs(directory, tracks=("repeatmasker", "simple_repeat")), workers=1
    )

    found = partial.annotate([locus(1, 10_100)])

    assert found[1]["in_repeat_masker"] is True
    assert "in_segmental_duplication" not in found[1]


def test_declared_fields_cover_everything_emitted(source):
    found = source.annotate([locus(1, 10_100), locus(2, 10_600), locus(3, 11_600)])
    emitted = {key for payload in found.values() for key in payload}

    assert emitted <= set(source.fields), f"undeclared: {emitted - set(source.fields)}"


class TestOverlapSweep:
    """The interval walk, which was quadratic.

    Every locus scanned every interval: a realistic batch is 25,000 loci against
    13,786 RepeatMasker intervals, and on the real catalog that measured 13.5s
    per track per batch against 0.013s for the sweep -- 1,015x, on identical
    output. Over a whole-trio run it was 86 minutes, 62% of total wall time.

    Because both algorithms return the same answers, no correctness test can
    catch a revert to the slow one. What these protect is the sweep's own
    fragility: it is silently wrong if loci are unordered, if an interval that
    began early and runs long is pruned too eagerly, or if "first overlapping in
    sorted order" stops being the one reported.
    """

    @staticmethod
    def naive(group, intervals):
        """The implementation this replaced, kept as the oracle."""
        out = []
        for locus in group:
            start = int(locus["pos"])
            end = start + max(1, len(str(locus["ref"]))) - 1
            hit = next((c for lo, hi, c in intervals if lo <= end and hi >= start), None)
            if hit is not None:
                out.append((locus["key"], hit))
        return sorted(out, key=lambda r: r[0])

    @staticmethod
    def swept(group, intervals):
        return sorted(
            ((locus["key"], hit) for locus, hit in _overlaps(group, intervals)),
            key=lambda r: r[0],
        )

    def test_agrees_with_the_naive_scan_on_random_input(self):
        """A differential test is the only thing that really proves equivalence:
        the sweep's edge cases are the ones nobody thinks to enumerate."""
        rng = random.Random(20260821)
        for trial in range(200):
            intervals = []
            for _ in range(rng.randint(0, 40)):
                lo = rng.randint(1, 500)
                intervals.append((lo, lo + rng.randint(0, 120), [f"c{lo}"]))
            intervals.sort()
            group = [
                {"pos": rng.randint(1, 600), "ref": "A" * rng.randint(1, 25), "key": i}
                for i in range(rng.randint(0, 60))
            ]
            assert self.swept(group, intervals) == self.naive(group, intervals), (
                f"trial {trial} diverged"
            )

    def test_finds_an_interval_that_began_long_before_the_locus(self):
        """A segmental duplication can span megabases. Pruning it when the next
        locus starts after its *start* rather than after its *end* would lose
        exactly the large-scale features the segdup track exists to report."""
        intervals = [(1, 1_000_000, ["segdup"])]
        group = [{"pos": 900_000, "ref": "A", "key": 1}]

        assert self.swept(group, intervals) == [(1, ["segdup"])]

    def test_reports_the_first_overlapping_interval_in_sorted_order(self):
        """Nested and overlapping repeats are common. Which one is reported has
        to stay stable, or the same allele gets a different repeat_class between
        runs."""
        intervals = [(10, 200, ["outer"]), (50, 60, ["inner"])]
        group = [{"pos": 55, "ref": "A", "key": 1}]

        assert self.swept(group, intervals) == [(1, ["outer"])]

    def test_sorts_the_loci_itself(self):
        """The sweep is silently wrong on unordered loci, and the caller sorting
        them is a fact that lives in a different file."""
        intervals = [(100, 110, ["a"]), (300, 310, ["b"])]
        group = [
            {"pos": 305, "ref": "A", "key": "late"},
            {"pos": 105, "ref": "A", "key": "early"},
        ]

        assert self.swept(group, intervals) == [("early", ["a"]), ("late", ["b"])]

    def test_a_deletion_spanning_into_a_repeat_is_found(self):
        """The reason the query uses the ref span at all: an indel can start
        outside a repeat and end inside it, and those are the ones BP3 is about."""
        intervals = [(100, 200, ["repeat"])]
        group = [{"pos": 95, "ref": "ACGTTTT", "key": 1}]   # spans 95..101

        assert self.swept(group, intervals) == [(1, ["repeat"])]

    def test_a_long_locus_does_not_lend_its_intervals_to_a_later_short_one(self):
        """The bug the differential test found.

        Admission is driven by each locus's end, so a long deletion pulls in
        intervals that start beyond where a later, shorter locus ends. Reporting
        the first active interval unchecked handed that locus a repeat it does
        not sit in -- a false in_repeat_masker, which BP3 would then read as a
        reason to discount a real variant."""
        intervals = [(150, 160, ["far"])]
        group = [
            {"pos": 100, "ref": "A" * 60, "key": "long"},   # spans 100..159, overlaps
            {"pos": 110, "ref": "A", "key": "short"},       # spans 110..110, does not
        ]

        assert self.swept(group, intervals) == [("long", ["far"])]

    def test_no_intervals_and_no_loci_are_both_fine(self):
        assert self.swept([], [(1, 5, ["x"])]) == []
        assert self.swept([{"pos": 1, "ref": "A", "key": 1}], []) == []


# GIAB's stratification BEDs are three columns, where the UCSC tracks carry
# detail after the interval. The first five rows of v3.6's GRCh38
# alldifficultregions, as published.
def test_reads_giab_difficult_regions_from_a_three_column_bed(tmp_path):
    giab = GenomicContextSource(_Catalogs(_build(tmp_path, ("giab_difficult",)), ("giab_difficult",)), workers=1)

    found = giab.annotate([locus(1, 10_000), locus(2, 10_001), locus(3, 207_666), locus(4, 207_667),
                           locus(5, 257_667)])

    assert {key: payload.get("in_giab_difficult") for key, payload in found.items()} == {2: True, 3: True, 5: True}
    assert "low_complexity_region" in found[2]   # computed for every locus a track found


def test_a_deletion_reaching_into_a_difficult_region_is_flagged(tmp_path):
    giab = GenomicContextSource(_Catalogs(_build(tmp_path, ("giab_difficult",)), ("giab_difficult",)), workers=1)

    found = giab.annotate([locus(1, 9_998, ref="AAAA", alt="A")])

    assert found[1]["in_giab_difficult"] is True
