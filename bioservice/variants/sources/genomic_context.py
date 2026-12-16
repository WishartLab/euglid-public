"""What kind of sequence the variant sits in: repeats, and duplicated regions.

Three UCSC tracks, as bgzipped BED with tabix indexes. Unlike every other source
here the match is an interval overlap, not an exact allele — the question is about
the locus, not the substitution.

Why it earns its place:

**BP3** is "in-frame indel in a repetitive region without known function", and
without a repeat track it cannot be evaluated at all. The ACMG suggester currently
asserts PM4 on every in-frame indel while disclaiming that it has not checked the
exclusion. This is the check.

**Segmental duplications** are where short-read callers produce their false
positives: two near-identical copies of a sequence, reads mismapping between them.
A de novo call inside a 99%-identity segdup deserves different treatment from one
in unique sequence, and a reviewer cannot tell them apart from the VCF.

**Simple repeats** (tandem repeats from TRF) are the other systematic source of
spurious indel calls.

**GIAB's difficult regions** (Genome in a Bottle stratifications v3.6, GRCh38,
the `alldifficultregions` union: tandem repeats and homopolymers, segmental
duplications, low mappability, the MHC, extreme GC and the like) are where its
benchmarks find short-read calls least reliable. Rails' call-confidence verdict
reads the flag as one of its site checks (docs/VARIANT_PIPELINE.md, "Call
confidence"). The file is three columns, so the track has no detail fields.

None of this is filtered on automatically. It is reported, because deciding what
to do about a variant in a segdup is a judgement about the study, not about the
variant.
"""
from __future__ import annotations

import logging
import os
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .. import binaries
from .base import normalise_contig

log = logging.getLogger(__name__)

# name -> (catalog key, the payload keys it produces, extra column indexes).
#
# BED layout is chrom, start, end, then track-specific columns:
#   repeatmasker         3=name 4=class 5=family 6=score
#   segmental_duplication 3=match locus 4=strand 5=other chrom 6=fraction match
#   simple_repeat        3=source 4=period 5=copies 6=consensus size
TRACKS = {
    "repeat_masker": {
        "catalog": "repeatmasker",
        "flag": "in_repeat_masker",
        "detail": {"repeat_class": 4, "repeat_family": 5, "repeat_name": 3},
    },
    "segmental_duplication": {
        "catalog": "segmental_duplication",
        "flag": "in_segmental_duplication",
        "detail": {"segdup_identity": 6, "segdup_partner": 3},
    },
    "simple_repeat": {
        "catalog": "simple_repeat",
        "flag": "in_simple_repeat",
        "detail": {"simple_repeat_period": 4, "simple_repeat_copies": 5},
    },
    "giab_difficult": {
        "catalog": "giab_difficult",
        "flag": "in_giab_difficult",
        "detail": {},
    },
}

# Repeat classes that are structurally repetitive in the sense BP3 means. A
# variant inside a protein-coding LINE-derived exon is not what the criterion is
# about, but a tandem or satellite repeat is.
LOW_COMPLEXITY_CLASSES = {"Simple_repeat", "Low_complexity", "Satellite"}


class GenomicContextSource:
    name = "genomic_context"
    fields = [
        "in_repeat_masker", "repeat_class", "repeat_family", "repeat_name",
        "in_segmental_duplication", "segdup_identity", "segdup_partner",
        "in_simple_repeat", "simple_repeat_period", "simple_repeat_copies",
        "low_complexity_region", "in_giab_difficult",
    ]

    def __init__(self, catalogs, workers: int | None = None):
        self.catalogs = catalogs
        self.workers = workers or int(os.environ.get("VARIANT_QUERY_WORKERS", 0)) \
            or max(1, min(8, (os.cpu_count() or 2) - 1))

    def available(self) -> tuple[bool, str]:
        status = next((s for s in self.catalogs.report() if s.name == self.name), None)
        if status is None:
            return False, "unknown source"
        if not status.available:
            return False, status.detail
        usable, detail = binaries.available("tabix")
        return (True, status.detail) if usable else (False, detail)

    def annotate(self, loci) -> dict:
        by_contig = defaultdict(list)
        for locus in loci:
            by_contig[normalise_contig(locus["chrom"])].append(locus)
        if not by_contig:
            return {}

        # One tabix pass per (track, contig). Three tracks over one contig is
        # three sequential passes serially and one wall-clock pass in parallel,
        # and they touch different files so they do not contend.
        work = []
        for track, spec in TRACKS.items():
            path = self.catalogs.context_path(spec["catalog"])
            if not path or not Path(path).exists():
                log.info("%s: no %s catalog, skipping that track", self.name, track)
                continue
            for contig, group in by_contig.items():
                group.sort(key=lambda l: int(l["pos"]))
                work.append((track, str(path), contig, group))
        if not work:
            return {}

        out: dict[object, dict] = {}
        with ThreadPoolExecutor(max_workers=min(self.workers, len(work))) as pool:
            for future in as_completed([pool.submit(self._query, *item) for item in work]):
                for key, payload in future.result().items():
                    out.setdefault(key, {}).update(payload)

        for payload in out.values():
            payload["low_complexity_region"] = bool(
                payload.get("in_simple_repeat")
                or payload.get("repeat_class") in LOW_COMPLEXITY_CLASSES
            )
        return out

    def _query(self, track: str, path: str, contig: str, group: list) -> dict:
        spec = TRACKS[track]

        # An allele spans ref length bases from pos, so a deletion can start
        # outside a repeat and end inside it. Querying only the start position
        # would miss exactly the indels BP3 is about.
        with tempfile.NamedTemporaryFile("w", suffix=".regions", delete=False) as fh:
            for locus in group:
                span = max(1, len(str(locus["ref"])))
                fh.write(f"{contig}\t{locus['pos']}\t{int(locus['pos']) + span - 1}\n")
            regions = fh.name

        try:
            proc = subprocess.run(
                [self._tabix(), "-R", regions, path],
                capture_output=True, text=True, check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"tabix failed on {track}/{contig}: {proc.stderr[-400:]}")
        finally:
            Path(regions).unlink(missing_ok=True)

        intervals = []
        for line in proc.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) < 3:
                continue
            try:
                # BED is 0-based half-open; converted to 1-based inclusive here so
                # the comparison against a VCF position is like for like.
                intervals.append((int(cols[1]) + 1, int(cols[2]), cols))
            except ValueError:
                continue
        if not intervals:
            return {}
        intervals.sort()

        out: dict[object, dict] = {}
        for locus, hit in _overlaps(group, intervals):
            payload = {spec["flag"]: True}
            for out_key, index in spec["detail"].items():
                if index < len(hit) and hit[index] not in ("", ".", "NA"):
                    payload[out_key] = _coerce(hit[index])
            out[locus["key"]] = payload
        return out

    @staticmethod
    def _tabix() -> str:
        return binaries.resolve("tabix")


def _overlaps(group, intervals):
    """Yield (locus, cols) for each locus that overlaps an interval.

    Both sequences are walked once. The obvious implementation -- scan every
    interval for every locus -- is what this replaces, and it is quadratic: a
    realistic batch is 25,000 loci against 13,786 RepeatMasker intervals, and
    measured on the real catalog that took 13.5s per track per batch against
    0.013s here, a 1,015x difference on byte-identical output. Over a whole-trio
    run it was 86 minutes, 62% of the annotation's total wall time.

    Semantics are preserved exactly: the interval reported is the first that
    overlaps in (start, end) order, which is what the scan returned. `active`
    holds intervals already begun and not yet ended, in that same order, so
    active[0] is that interval.

    Requires `intervals` sorted and sorts `group` itself rather than trusting the
    caller -- the sweep is silently wrong on unordered loci, and 25 ms of sorting
    is not worth making that a caller's responsibility to remember.
    """
    index = 0
    active: list = []
    for locus in sorted(group, key=lambda l: int(l["pos"])):
        start = int(locus["pos"])
        end = start + max(1, len(str(locus["ref"]))) - 1

        # Admit every interval that has begun by the time this locus ends.
        while index < len(intervals) and intervals[index][0] <= end:
            active.append(intervals[index])
            index += 1

        # Drop the ones that ended before it started. Loci ascend, so an interval
        # dropped here can never be needed again.
        if active:
            active = [entry for entry in active if entry[1] >= start]

        # active is ordered by start, so active[0] is the first overlapping
        # interval -- but only if it has actually begun. Admission is driven by
        # each locus's *end*, and a long deletion pulls in intervals that start
        # beyond a later, shorter locus: reporting active[0] unchecked hands that
        # locus a repeat it does not sit in. Nothing later can qualify either,
        # since every following entry starts at least as late.
        if active and active[0][0] <= end:
            yield locus, active[0][2]


def _coerce(raw: str):
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        return raw
