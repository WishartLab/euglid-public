"""gnomAD's mitochondrial frequencies, and the fact that chrM is not diploid.

Before this, a chrM variant got a gene symbol and **no frequency at all**:
`Catalogs.CONTIGS` covers chr1-22, X and Y, so the nuclear gnomAD catalogs have
nothing to say about chrM, and every rarity predicate written as `lt_or_null`
passed it. A mitochondrial variant sailed through the filter that exists to remove
common ones — which matters here more than most places, because the study this
pipeline reproduces lists mitochondrial encephalopathy (HP:0006789) as its first
phenotype.

**Heteroplasmy is a measurement, not a genotype.** A cell carries hundreds of
mitochondria and a variant can be in any fraction of them, so gnomAD reports two
disjoint carrier frequencies — `AF_hom` for individuals at or near homoplasmy and
`AF_het` for those below it — rather than one AF over diploid genotypes. They are
summed here into a single carrier frequency, because a rarity filter asks how much
of the population carries the allele and both groups do.

This source also sets `mitochondrial`, which is the marker every downstream rule
uses to decline reasoning that assumes two copies of a chromosome. The decision
recorded for E9 was to flag heteroplasmy rather than model it: nothing here invents
a zygosity for a locus that does not have one.
"""
from __future__ import annotations

import logging
import subprocess
from pathlib import Path

from .. import binaries
from .base import normalise_contig

log = logging.getLogger(__name__)

CONTIG = "chrM"
NULLS = {".", "", "NA", "NaN", "nan"}

# gnomAD mito INFO field -> the payload key. Deliberately prefixed `gnomad_mito_`
# rather than reusing `gnomad_genome_*`: they are different denominators over a
# different ploidy, and a predicate written against one must not silently read the
# other.
FIELD_MAP = {
    "AN": "gnomad_mito_an",
    "AC_hom": "gnomad_mito_ac_hom",
    "AC_het": "gnomad_mito_ac_het",
    "AF_hom": "gnomad_mito_af_hom",
    "AF_het": "gnomad_mito_af_het",
    "max_hl": "gnomad_mito_max_heteroplasmy",
    # Mitochondrial-specific pathogenicity predictors. Neither has a nuclear
    # equivalent, and for tRNA variants they are the field's usual evidence.
    "mitotip_trna_prediction": "mitotip_prediction",
    "pon_mt_trna_prediction": "pon_mt_trna_prediction",
    "hap_defining_variant": "mito_haplogroup_defining",
}

NUMERIC = {
    "gnomad_mito_an", "gnomad_mito_ac_hom", "gnomad_mito_ac_het",
    "gnomad_mito_af_hom", "gnomad_mito_af_het", "gnomad_mito_max_heteroplasmy",
}


class MitochondrialSource:
    name = "gnomad_mito"

    def __init__(self, catalogs) -> None:
        self.catalogs = catalogs
        self.fields = sorted(set(FIELD_MAP.values())) + [
            "gnomad_mito_af_carrier", "mitochondrial",
        ]

    def available(self) -> tuple[bool, str]:
        path = self.catalogs.mitochondrial_path()
        if not path or not Path(path).exists():
            return False, "no gnomAD mitochondrial catalog found"
        if not Path(str(path) + ".tbi").exists():
            return False, f"{Path(path).name} has no tabix index"
        usable, detail = binaries.available("bcftools")
        return (True, "gnomAD v3.1 chrM") if usable else (False, detail)

    def annotate(self, loci) -> dict:
        wanted = [l for l in loci if normalise_contig(l["chrom"]) == CONTIG]
        if not wanted:
            return {}

        path = self.catalogs.mitochondrial_path()
        if not path or not Path(path).exists():
            return {}

        # chrM is 16,569 bases and the catalog is 18,164 records. One pass over the
        # whole thing is cheaper than a tabix seek per locus and needs no sorting.
        records = self._read_all(str(path))
        out: dict[object, dict] = {}
        for locus in wanted:
            payload = {
                # Set for every chrM locus, matched or not. It is a statement about
                # the contig rather than about the lookup, and rules that decline
                # diploid reasoning need it even where gnomAD has nothing.
                "mitochondrial": True,
            }
            hit = records.get((int(locus["pos"]), locus["ref"].upper(), locus["alt"].upper()))
            if hit:
                payload.update(hit)
                hom = hit.get("gnomad_mito_af_hom")
                het = hit.get("gnomad_mito_af_het")
                if hom is not None or het is not None:
                    # Disjoint groups — an individual is counted in one or the
                    # other — so the carrier frequency is their sum, not the max.
                    payload["gnomad_mito_af_carrier"] = round((hom or 0.0) + (het or 0.0), 8)
            out[locus["key"]] = payload
        return out

    def _read_all(self, path: str) -> dict:
        query = "%POS\t%REF\t%ALT\t" + "\t".join(f"%INFO/{f}" for f in FIELD_MAP)
        proc = subprocess.run(
            [binaries.resolve("bcftools"), "query", "-f", query + "\n", path],
            capture_output=True, text=True, check=False,
        )
        if proc.returncode != 0:
            log.warning("gnomad_mito: bcftools query failed: %s", proc.stderr.strip()[:200])
            return {}

        keys = list(FIELD_MAP.values())
        records: dict[tuple, dict] = {}
        for line in proc.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) < 3 + len(keys):
                continue
            pos, ref, alt = int(cols[0]), cols[1].upper(), cols[2].upper()
            entry = {}
            for key, raw in zip(keys, cols[3:]):
                if raw in NULLS:
                    continue
                if key in NUMERIC:
                    try:
                        entry[key] = float(raw)
                    except ValueError:
                        continue
                else:
                    entry[key] = raw
            records[(pos, ref, alt)] = entry
        return records
