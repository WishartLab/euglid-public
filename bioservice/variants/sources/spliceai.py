"""SpliceAI's precomputed delta scores (X8).

Illumina publishes SpliceAI's predictions for every SNV, and every 1-base insertion
and 1-4 base deletion, within GENCODE genes, as two bgzipped VCFs per build. The
masked files are the ones for interpretation: they zero the scores for gains of a
splice site that is already annotated and losses of one that is not, which are not
splice-altering. ClinGen's splicing subgroup calibrated them (Walker et al. 2023):
a maximum delta score of 0.2 or more supports PP3, 0.1 or less supports BP4 and,
for a synonymous change, BP7.

The INFO field is `SpliceAI=ALT|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL`,
comma-separated where the variant falls in more than one gene. The entry with the
largest delta score is kept, with its gene, because that is the prediction the
criteria read; the per-gene detail would need the caller's gene to choose, and the
source does not know it.

Free for academic and not-for-profit use; commercial use needs a licence from
Illumina. The files are downloaded from Illumina BaseSpace by the operator, which
needs an Illumina account, and are not fetched here.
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

SCORES = ("ds_ag", "ds_al", "ds_dg", "ds_dl")
POSITIONS = ("dp_ag", "dp_al", "dp_dg", "dp_dl")


class SpliceAISource:
    name = "spliceai"
    fields = ["spliceai_ds_max", "spliceai_gene"] + [f"spliceai_{k}" for k in SCORES + POSITIONS]

    # A lookup here costs about 6 ms a locus in these dense files and almost nothing
    # to start, so small groups are still worth spreading over the workers. At
    # 2,000 the 2,259 rare loci of a 25,000-locus trio batch ran as two queries:
    # 3.2 s, against 2.0 s at 250 with the same 521 scores. A whole batch still
    # splits into one chunk per worker.
    MIN_CHUNK = 250

    def __init__(self, catalogs, workers: int | None = None):
        self.catalogs = catalogs
        self.workers = workers or int(os.environ.get("VARIANT_QUERY_WORKERS", 0)) \
            or max(1, min(8, (os.cpu_count() or 2) - 1))
        self._contig_style: dict[str, str] = {}

    def available(self) -> tuple[bool, str]:
        status = next((s for s in self.catalogs.report() if s.name == self.name), None)
        if status is None:
            return False, "unknown source"
        if not status.available:
            return False, status.detail
        usable, detail = binaries.available("bcftools")
        return (True, status.detail) if usable else (False, detail)

    def annotate(self, loci) -> dict:
        chunks = []
        for path in self.catalogs.spliceai_paths():
            groups = defaultdict(list)
            for locus in loci:
                if self._holds(path, locus):
                    groups[normalise_contig(locus["chrom"])].append(locus)
            style = self._style(path)
            for contig, group in groups.items():
                group = sorted(group, key=lambda l: int(l["pos"]))
                named = contig if style == "chr" else contig.removeprefix("chr")
                chunks.extend(self._split(str(path), named, group))

        out: dict[object, dict] = {}
        if not chunks:
            return out
        if len(chunks) == 1:
            self._merge(out, self._query(*chunks[0]))
            return out
        with ThreadPoolExecutor(max_workers=min(self.workers, len(chunks))) as pool:
            for future in as_completed([pool.submit(self._query, *c) for c in chunks]):
                self._merge(out, future.result())
        return out

    # Each locus is asked only of the file that can hold it: the SNV file holds
    # single-base substitutions and nothing else, the indel file insertions and
    # deletions and nothing else (checked across BRCA1: 403,941 and 1,077,226
    # records), and a match is exact on position and alleles. Asked of both, every
    # SNV of a whole genome was also looked up in the 68.8 GB indel file, and those
    # lookups were the slowest step of a batch: up to 34 s, against 12 s for the
    # SNV file and about 10 s for every other source. A same-length change of more
    # than one base is in neither file and is asked of neither.
    @staticmethod
    def _holds(path, locus) -> bool:
        name = Path(path).name
        ref, alt = len(str(locus["ref"])), len(str(locus["alt"]))
        if ".snv." in name:
            return ref == 1 and alt == 1
        if ".indel." in name:
            return ref != alt
        return True

    def _split(self, path: str, contig: str, group: list) -> list:
        if len(group) <= self.MIN_CHUNK or self.workers <= 1:
            return [(path, contig, group)]
        size = max(self.MIN_CHUNK, -(-len(group) // self.workers))
        return [(path, contig, group[i:i + size]) for i in range(0, len(group), size)]

    # The SNV and indel files hold different alleles, so one allele is answered by
    # at most one of them; a second answer would only come from a malformed file,
    # and the larger score is the conservative one to keep.
    @staticmethod
    def _merge(out: dict, found: dict) -> None:
        for key, payload in found.items():
            if key not in out or payload["spliceai_ds_max"] > out[key]["spliceai_ds_max"]:
                out[key] = payload

    def _style(self, path) -> str:
        """`chr` or bare: Illumina's hg38 files name contigs `1`, `2`, ... and a
        regions file in the other convention matches nothing, silently."""
        key = str(path)
        if key not in self._contig_style:
            proc = subprocess.run([binaries.resolve("bcftools"), "view", "-h", key],
                                  capture_output=True, text=True, check=False)
            chr_named = any(line.startswith("##contig=<ID=chr") for line in proc.stdout.splitlines())
            self._contig_style[key] = "chr" if chr_named else "bare"
        return self._contig_style[key]

    def _query(self, path: str, contig: str, group: list) -> dict:
        # A regions file not ending in .bed, so positions stay 1-based inclusive.
        with tempfile.NamedTemporaryFile("w", suffix=".regions", delete=False) as fh:
            for locus in group:
                fh.write(f"{contig}\t{locus['pos']}\n")
            regions = fh.name
        try:
            proc = subprocess.run(
                [binaries.resolve("bcftools"), "query", "-R", regions,
                 "-f", "%POS\t%REF\t%ALT\t%INFO/SpliceAI\n", path],
                capture_output=True, text=True, check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"bcftools query failed on {contig}: {proc.stderr[-400:]}")
        finally:
            Path(regions).unlink(missing_ok=True)

        wanted = {(int(l["pos"]), str(l["ref"]).upper(), str(l["alt"]).upper()): l["key"] for l in group}
        out: dict[object, dict] = {}
        for line in proc.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) < 4:
                continue
            pos, ref = int(cols[0]), cols[1].upper()
            for alt in cols[2].upper().split(","):
                key = wanted.get((pos, ref, alt))
                if key is None:
                    continue
                payload = parse_spliceai(cols[3], alt)
                if payload and (key not in out or payload["spliceai_ds_max"] > out[key]["spliceai_ds_max"]):
                    out[key] = payload
        return out


def parse_spliceai(info: str, alt: str) -> dict | None:
    """The highest-scoring entry for `alt` in one SpliceAI INFO value."""
    best = None
    for entry in str(info or "").split(","):
        parts = entry.split("|")
        if len(parts) < 10 or parts[0].upper() != alt:
            continue
        try:
            scores = [float(v) for v in parts[2:6]]
            positions = [int(v) for v in parts[6:10]]
        except ValueError:
            continue
        top = max(scores)
        if best is None or top > best["spliceai_ds_max"]:
            best = {"spliceai_ds_max": round(top, 4), "spliceai_gene": parts[1] or None}
            best.update({f"spliceai_{k}": round(v, 4) for k, v in zip(SCORES, scores)})
            best.update({f"spliceai_{k}": v for k, v in zip(POSITIONS, positions)})
    if best and best["spliceai_gene"] is None:
        best.pop("spliceai_gene")
    return best
