"""gnomAD allele frequencies, read from the field-projected catalogs.

The projected files are drop-in substitutes for gnomAD's own — same loci, same
order, same coordinates — carrying ten INFO fields instead of 415. Reading them is
otherwise ordinary tabix work.

Two details decide whether this returns right answers or plausible wrong ones:

Multi-allelic sites. A gnomAD record can carry several ALTs, and AF/AC/nhomalt are
per-ALT arrays. The value for our allele is at the index of *our* ALT in that
record's ALT list. Taking element zero would silently attribute the first ALT's
frequency to every allele at the site — a common allele's frequency assigned to a
rare one, which is exactly backwards for a rarity filter.

Batching. Every lookup is a tabix seek, so loci are grouped by contig and sorted by
position, turning a batch into one forward pass per contig instead of thousands of
random seeks.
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

# INFO field -> the payload key the filter cascade reads. `AF` becomes
# gnomad_exome_all / gnomad_genome_all, which is what the cascade's rarity
# predicates name; the rest are evidence-panel detail.
FIELD_MAP = {
    "AF": "all",
    "AC": "ac",
    "AN": "an",
    "nhomalt": "nhomalt",
    "AF_grpmax": "af_grpmax",
    "grpmax": "grpmax",
    "fafmax_faf95_max": "faf95_max",
}


class GnomadSource:
    def __init__(self, dataset: str, catalogs, workers: int | None = None):
        # dataset is "exomes" or "genomes"; prefix matches the cascade's field names.
        self.dataset = dataset
        self.prefix = f"gnomad_{'exome' if dataset == 'exomes' else 'genome'}"
        self.name = f"gnomad_{dataset}"
        self.catalogs = catalogs
        self.fields = [f"{self.prefix}_{suffix}" for suffix in FIELD_MAP.values()] \
            + [f"{self.prefix}_filter"]
        # Bounded so a burst of concurrent requests cannot fork the box to death.
        self.workers = workers or int(os.environ.get("VARIANT_QUERY_WORKERS", 0)) \
            or max(1, min(8, (os.cpu_count() or 2) - 1))

    def available(self) -> tuple[bool, str]:
        status = next(
            (s for s in self.catalogs.report() if s.name == self.name), None
        )
        if status is None:
            return False, "unknown source"
        if not status.available:
            return False, status.detail
        usable, detail = binaries.available("bcftools")
        return (True, status.detail) if usable else (False, detail)

    def annotate(self, loci) -> dict:
        by_contig = defaultdict(list)
        for locus in loci:
            by_contig[normalise_contig(locus["chrom"])].append(locus)

        out: dict[object, dict] = {}
        work: list[tuple[str, str, list]] = []
        for contig, group in by_contig.items():
            path = self.catalogs.gnomad_path(self.dataset, contig)
            if not path or not Path(path).exists():
                # A partially built catalog is a normal state; the per-source status
                # reports the gap. Here we simply have nothing to say about these loci.
                log.info("%s: no catalog for %s, %d loci unannotated",
                         self.name, contig, len(group))
                continue
            group.sort(key=lambda l: int(l["pos"]))
            work.append((str(path), contig, group))

        if not work:
            return out

        # One bcftools process per chunk, in parallel.
        #
        # Serially this measured ~740 loci/sec — about two hours for a whole-genome
        # trio against genomes alone. The work is a decompress-and-seek loop over
        # multi-GB BGZF, so it parallelises almost linearly, and bcftools is a
        # subprocess: the GIL is released while each one runs.
        #
        # Chunks are split by POSITION within a contig, not round-robin, so each
        # process still walks a contiguous ascending range. Interleaving the loci
        # would give every process the whole contig to seek across and undo the
        # locality the caller went to the trouble of providing.
        chunks = [c for item in work for c in self._split(*item)]
        if len(chunks) == 1:
            path, contig, group = chunks[0]
            out.update(self._query_contig(path, contig, group))
            return out

        with ThreadPoolExecutor(max_workers=min(self.workers, len(chunks))) as pool:
            futures = [pool.submit(self._query_contig, *c) for c in chunks]
            for future in as_completed(futures):
                out.update(future.result())
        return out

    # Split one contig's sorted loci into roughly equal position ranges, one per
    # worker, but never into chunks so small that bcftools start-up dominates.
    MIN_CHUNK = 2_000

    def _split(self, path: str, contig: str, group: list) -> list:
        if len(group) <= self.MIN_CHUNK or self.workers <= 1:
            return [(path, contig, group)]
        size = max(self.MIN_CHUNK, -(-len(group) // self.workers))
        return [(path, contig, group[i:i + size]) for i in range(0, len(group), size)]

    # One bcftools pass per contig, driven by a regions file, rather than a pysam
    # fetch per locus.
    #
    # Per-locus fetch measured 486 loci/sec regardless of batch size — about 2 ms
    # each, nearly all of it Python-side iterator and record-parsing overhead, which
    # works out at three hours for a whole-genome trio against genomes alone.
    # bcftools does the same walk in C and emits only the columns asked for.
    #
    # Streaming the contig without a regions file would be worse, not better:
    # gnomAD genomes carries roughly one record every 4 bp against our one locus
    # every ~590 bp, so an unrestricted pass would parse ~150 records for each one
    # wanted.
    def _query_contig(self, path: str, contig: str, group: list) -> dict:
        # A regions file whose name does NOT end in .bed, so bcftools reads it as
        # 1-based inclusive positions. A .bed suffix would silently switch it to
        # 0-based half-open and shift every lookup by one base.
        # FILTER is read alongside the frequencies because a frequency from a site
        # gnomAD itself rejected is not a frequency. 17% of gnomAD's rare sites
        # carry AC0, AS_VQSR or InbreedingCoeff, and every AC0 site reports
        # AF=0 — indistinguishable, downstream, from an allele genuinely absent
        # from 800,000 people.
        fmt = "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t" + "\t".join(
            f"%INFO/{key}" for key in FIELD_MAP
        ) + "\n"

        with tempfile.NamedTemporaryFile("w", suffix=".regions", delete=False) as fh:
            for locus in group:
                fh.write(f"{contig}\t{locus['pos']}\n")
            regions = fh.name

        try:
            proc = subprocess.run(
                [self._bcftools(), "query", "-R", regions, "-f", fmt, path],
                capture_output=True, text=True, check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"bcftools query failed on {contig}: {proc.stderr[-400:]}"
                )
        finally:
            Path(regions).unlink(missing_ok=True)

        # Index our loci so catalog rows can be matched by exact allele rather than
        # by position alone — a position can carry several distinct alleles.
        wanted = {}
        for locus in group:
            key = (int(locus["pos"]), str(locus["ref"]).upper(), str(locus["alt"]).upper())
            wanted[key] = locus["key"]

        out: dict[object, dict] = {}
        suffixes = list(FIELD_MAP.values())
        for line in proc.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) < 5 + len(suffixes):
                continue
            pos, ref, alts = int(cols[1]), cols[2].upper(), cols[3].upper().split(",")
            # Site-level, so every ALT at a multi-allelic site shares it.
            site_filter = cols[4]
            for index, alt in enumerate(alts):
                key = wanted.get((pos, ref, alt))
                if key is None:
                    continue
                payload = self._row_payload(cols[5:], suffixes, index)
                if site_filter not in (".", ""):
                    payload[f"{self.prefix}_filter"] = site_filter
                out[key] = payload
        return out

    def _row_payload(self, values: list[str], suffixes: list[str], index: int) -> dict:
        payload = {}
        for suffix, raw in zip(suffixes, values):
            if raw in (".", "", None):
                continue
            # Number=A fields arrive comma-separated, one entry per ALT. The value
            # for our allele is at the index of OUR alt, not element zero — taking
            # the first would attribute a common allele's frequency to a rare one.
            part = raw.split(",")[index] if "," in raw else raw
            if part in (".", ""):
                continue
            payload[f"{self.prefix}_{suffix}"] = _coerce(part)
        return payload

    @staticmethod
    def _bcftools() -> str:
        return binaries.resolve("bcftools")


def _coerce(raw: str):
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        return raw
