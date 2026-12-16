"""How many gnomAD samples could actually be genotyped here.

PM2 asks whether an allele is rare. Absence from gnomAD answers that only where
gnomAD could see the site — and there are millions of positions where it could
not, because no sample was sequenced deeply enough, or the site sits outside the
exome capture region. At those positions "not observed" records the region rather
than the allele, and treating it as rarity is how a variant nobody could have
called becomes evidence of being rare.

The suggester already approximates this with the UCSC mappability tracks, which
say whether *anyone* could align reads there. This is the exact measurement for
gnomAD specifically: the allele number at every site in the callset, which is
twice the number of samples with a confident genotype.

The catalog is a projection of gnomAD's own all-sites AN release — `chrom pos AN`
plus the capture-region flags for exomes — bgzipped and tabix-indexed. The
denominator is the release's maximum observed AN rather than a published sample
count, so the fraction is measured against what the callset actually achieved.
"""
from __future__ import annotations

import json
import logging
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .. import binaries
from .base import normalise_contig

log = logging.getLogger(__name__)

# Maximum allele number observed in each v4.1 release, measured from the
# projection rather than taken from a sample count in a paper: a release's
# effective denominator is what its own best-covered site reached.
#
# These are the v4.1 values and they are a fallback, not the source of truth.
# `rake gnomad_an:project` writes the maximum it measured into a manifest beside
# the catalog, and that is preferred where it exists — otherwise a newer release
# with a different denominator would be divided by these numbers and every
# callable fraction would be quietly wrong by a constant factor.
MAX_AN = {"exomes": 1_461_894, "genomes": 152_312}

# Below this share of the callset, "absent from gnomAD" is a statement about
# coverage rather than about the allele. gnomAD's own recommendation for calling a
# site adequately covered is 50% of samples at 20x; this is the allele-number
# analogue and is deliberately the same order.
WELL_COVERED = 0.5


class CallabilitySource:
    name = "gnomad_callability"

    # Positions per tabix process. The catalogs hold every site in the callset, so
    # nearly every position in a batch costs its own BGZF block decompress: single-
    # threaded CPU work that took 21-23 s of a 25,000-allele batch as one process
    # per dataset. Split the way DbnsfpSource splits its lookups; below this size a
    # chunk is not worth a process.
    MIN_CHUNK = 2_000

    def __init__(self, catalogs, workers: int | None = None) -> None:
        self.catalogs = catalogs
        self._max_an: dict[str, int] = {}
        self.fields = [
            "gnomad_exome_an_site", "gnomad_genome_an_site",
            "gnomad_callable_fraction", "gnomad_site_well_covered",
            "gnomad_outside_capture_region",
        ]
        self.workers = workers or int(os.environ.get("VARIANT_QUERY_WORKERS", 0)) \
            or max(1, min(8, (os.cpu_count() or 2) - 1))

    def available(self) -> tuple[bool, str]:
        present = [d for d in ("exomes", "genomes") if self._path(d)]
        if not present:
            return False, "no projected gnomAD all-sites AN catalog found"
        usable, detail = binaries.available("tabix")
        return (True, ", ".join(present)) if usable else (False, detail)

    def _path(self, dataset: str) -> Path | None:
        root = self.catalogs.catalog_root
        if not root:
            return None
        path = root / "projected" / "gnomad_an" / f"{dataset}.an.tsv.bgz"
        index = Path(str(path) + ".tbi")
        return path if path.exists() and index.exists() else None

    def max_an(self, dataset: str) -> int:
        """The denominator this catalog was actually built against."""
        if dataset in self._max_an:
            return self._max_an[dataset]

        value = MAX_AN[dataset]
        path = self._path(dataset)
        if path:
            manifest = path.parent / f"{dataset}.an.manifest.json"
            try:
                recorded = int(json.loads(manifest.read_text())["max_an"])
                if recorded > 0:
                    value = recorded
            except (OSError, ValueError, KeyError, TypeError):
                # An unbuilt or hand-edited manifest is not a reason to refuse to
                # annotate; it is a reason to use the release constant and say so.
                log.info("%s: no measured max AN for %s, using the v4.1 constant %d",
                         self.name, dataset, value)
        self._max_an[dataset] = value
        return value

    def annotate(self, loci) -> dict:
        out: dict[object, dict] = {}
        datasets = [(d, p) for d in ("exomes", "genomes") if (p := self._path(d))]
        regions = sorted(
            {(normalise_contig(l["chrom"]), int(l["pos"])) for l in loci}
        )
        if not datasets or not regions:
            return out

        found = self._lookup(datasets, regions)
        # Applied in dataset order, exomes first, exactly as when the lookups ran
        # one after another.
        for dataset, _ in datasets:
            self._apply(dataset, found[dataset], loci, out)

        # The derived judgement, once both datasets have had their say. Exomes
        # first where a site is in both: a coding variant is what PM2 is usually
        # deciding about, and the exome callset is an order of magnitude larger.
        #
        # Except outside the capture region, where the exome number is a statement
        # about what was targeted rather than about what could be called. A deep
        # intronic site reaches 43% of the exome callset and 99.9% of the genome
        # one; taking the exome figure there would have PM2 withhold over coverage
        # on a site the genomes cover almost completely. This case only became
        # reachable when the genomes catalog was built.
        for payload in out.values():
            genome_an = payload.get("gnomad_genome_an_site")
            untargeted = payload.get("gnomad_outside_capture_region") is True

            an = payload.get("gnomad_exome_an_site")
            denominator = self.max_an("exomes")
            if an is None or (untargeted and genome_an is not None):
                an = genome_an
                denominator = self.max_an("genomes")
            if an is None:
                continue
            fraction = round(an / denominator, 4)
            payload["gnomad_callable_fraction"] = fraction
            payload["gnomad_site_well_covered"] = fraction >= WELL_COVERED
        return out

    def _lookup(self, datasets: list, regions: list) -> dict:
        """{dataset: {(contig, pos): (an, outside_capture)}} for every position.

        Both datasets and every chunk of positions at once. The two catalogs are
        independent files and a dataset's chunks are disjoint position ranges, so
        nothing here depends on which process finishes first.
        """
        work = [(dataset, path, chunk)
                for dataset, path in datasets for chunk in self._split(regions)]
        found: dict[str, dict] = {dataset: {} for dataset, _ in datasets}
        if len(work) == 1:
            dataset, path, chunk = work[0]
            found[dataset] = self._query(dataset, path, chunk)
            return found
        with ThreadPoolExecutor(max_workers=min(self.workers, len(work))) as pool:
            futures = {pool.submit(self._query, dataset, path, chunk): dataset
                       for dataset, path, chunk in work}
            for future in as_completed(futures):
                found[futures[future]].update(future.result())
        return found

    def _split(self, regions: list) -> list:
        if len(regions) <= self.MIN_CHUNK or self.workers <= 1:
            return [regions]
        size = max(self.MIN_CHUNK, -(-len(regions) // self.workers))
        return [regions[i:i + size] for i in range(0, len(regions), size)]

    def _query(self, dataset: str, path: Path, regions: list) -> dict:
        # One tabix call per chunk. `-R` takes a region file; building one is
        # cheaper than a process per locus by three orders of magnitude.
        query = "\n".join(f"{c}\t{p}\t{p}" for c, p in regions)
        proc = subprocess.run(
            [binaries.resolve("tabix"), "-R", "-", str(path)],
            input=query, capture_output=True, text=True, check=False,
        )
        if proc.returncode != 0:
            # Raised, as DbnsfpSource does, so the batch annotator reports this
            # source as failed for the batch and the run's receipt says so. This used
            # to log and carry on. With the batch split into chunks, that would leave
            # some of a batch's sites blank while the source reported success: a
            # partial field the filter cascade cannot tell from a complete one.
            raise RuntimeError(
                f"tabix failed on {dataset}: {proc.stderr.strip()[-400:]}"
            )

        found: dict[tuple, tuple[int, bool]] = {}
        for line in proc.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) < 3:
                continue
            try:
                found[(cols[0], int(cols[1]))] = (
                    int(cols[2]),
                    # The exome release flags sites outside its capture regions.
                    # An AN of zero there means "not targeted", which is a
                    # different fact from "targeted and not callable".
                    any(v == "true" for v in cols[3:5]),
                )
            except ValueError:
                continue
        return found

    def _apply(self, dataset: str, found: dict, loci, out: dict) -> None:
        key = "gnomad_exome_an_site" if dataset == "exomes" else "gnomad_genome_an_site"
        for locus in loci:
            hit = found.get((normalise_contig(locus["chrom"]), int(locus["pos"])))
            if hit is None:
                continue
            payload = out.setdefault(locus["key"], {})
            payload[key] = hit[0]
            if dataset == "exomes" and hit[1]:
                payload["gnomad_outside_capture_region"] = True
