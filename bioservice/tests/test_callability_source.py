"""Assert CallabilitySource divides by the denominator its catalog was built with.

`gnomad_callable_fraction` is AN over the largest AN the release reached, and that
maximum is a property of the file rather than of the paper describing it — samples
get dropped from a callset between a published count and a released VCF. The
projection measures it and writes it into a manifest; the source reads that in
preference to its own per-release constant.

The failure this guards is silent and uniform: with the wrong denominator every
fraction is wrong by a constant factor, `gnomad_site_well_covered` flips for a band
of sites near the threshold, and PM2 withholds — or fails to withhold — on all of
them at once. Nothing about the output would look wrong.

Run through real bgzip and tabix. The lookup is a tabix region query and the
mistakes worth catching live there.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants import binaries  # noqa: E402
from variants.sources.callability import MAX_AN, WELL_COVERED, CallabilitySource  # noqa: E402

pytestmark = pytest.mark.skipif(
    not (shutil.which("bgzip") and shutil.which("tabix")),
    reason="needs htslib bgzip/tabix",
)

# Four sites, in the shape `rake gnomad_an:project` writes: contig, position,
# AN, then the exome release's capture-region flags.
#
#   11719  AN 0 outside the capture region — never targeted
#   11720  AN 0 inside it — targeted and not callable, a different fact
#   11721  half of MEASURED_MAX, so exactly at the threshold
#   11722  the maximum this fixture release reached
MEASURED_MAX = 1_000_000
ROWS = [
    ("chr1", 11719, 0, "true", "true"),
    ("chr1", 11720, 0, "false", "false"),
    ("chr1", 11721, MEASURED_MAX // 2, "false", "false"),
    ("chr1", 11722, MEASURED_MAX, "false", "false"),
]


class _Catalogs:
    def __init__(self, root):
        self.catalog_root = root
        self.reference_fasta = None


def _build(tmp_path, manifest: bool):
    root = tmp_path / "v1"
    directory = root / "projected" / "gnomad_an"
    directory.mkdir(parents=True)

    plain = directory / "exomes.an.tsv"
    plain.write_text("".join("\t".join(str(c) for c in row) + "\n" for row in ROWS))
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    packed = directory / "exomes.an.tsv.bgz"
    (directory / "exomes.an.tsv.gz").rename(packed)
    subprocess.run(["tabix", "-f", "-s1", "-b2", "-e2", str(packed)], check=True)

    if manifest:
        (directory / "exomes.an.manifest.json").write_text(json.dumps(
            {"dataset": "exomes", "rows": len(ROWS), "max_an": MEASURED_MAX}
        ))
    return CallabilitySource(_Catalogs(root))


# Both datasets over the same two positions, so the exomes/genomes precedence can
# be exercised. 11719 is flagged outside the capture region; 11720 is not.
GENOME_MAX = 100_000
EXOME_ROWS = [
    ("chr1", 11719, 200_000, "true", "true"),
    ("chr1", 11720, 200_000, "false", "false"),
]
GENOME_ROWS = [
    ("chr1", 11719, 99_000),
    ("chr1", 11720, 99_000),
]


def _build_both(tmp_path):
    root = tmp_path / "v1"
    directory = root / "projected" / "gnomad_an"
    directory.mkdir(parents=True)

    for dataset, rows, maximum in (("exomes", EXOME_ROWS, MEASURED_MAX),
                                   ("genomes", GENOME_ROWS, GENOME_MAX)):
        plain = directory / f"{dataset}.an.tsv"
        plain.write_text("".join("\t".join(str(c) for c in row) + "\n" for row in rows))
        subprocess.run(["bgzip", "-f", str(plain)], check=True)
        packed = directory / f"{dataset}.an.tsv.bgz"
        (directory / f"{dataset}.an.tsv.gz").rename(packed)
        subprocess.run(["tabix", "-f", "-s1", "-b2", "-e2", str(packed)], check=True)
        (directory / f"{dataset}.an.manifest.json").write_text(json.dumps(
            {"dataset": dataset, "rows": len(rows), "max_an": maximum}
        ))
    return CallabilitySource(_Catalogs(root))


def locus(key, pos):
    return {"key": key, "chrom": "chr1", "pos": pos, "ref": "A", "alt": "T"}


def test_prefers_the_measured_denominator_over_the_release_constant(tmp_path):
    source = _build(tmp_path, manifest=True)
    assert source.max_an("exomes") == MEASURED_MAX
    assert MEASURED_MAX != MAX_AN["exomes"], "the fixture must not agree by accident"


def test_falls_back_to_the_constant_when_nothing_measured_it(tmp_path):
    """An unbuilt manifest is a reason to use the constant, not to refuse."""
    source = _build(tmp_path, manifest=False)
    assert source.max_an("exomes") == MAX_AN["exomes"]


def test_the_fraction_is_against_the_measured_maximum(tmp_path):
    source = _build(tmp_path, manifest=True)
    out = source.annotate([locus("half", 11721), locus("full", 11722)])

    assert out["half"]["gnomad_callable_fraction"] == 0.5
    assert out["full"]["gnomad_callable_fraction"] == 1.0
    # 0.5 is the threshold and the comparison is `>=`, so the half-covered site is
    # covered. Stated here because the boundary is the only part of WELL_COVERED
    # that a reader cannot infer from the constant.
    assert out["half"]["gnomad_site_well_covered"] is True
    assert WELL_COVERED == 0.5


def test_an_untargeted_site_is_not_the_same_as_an_uncallable_one(tmp_path):
    """Both have AN 0. Only one of them says anything about sequencing."""
    source = _build(tmp_path, manifest=True)
    out = source.annotate([locus("outside", 11719), locus("inside", 11720)])

    assert out["outside"]["gnomad_outside_capture_region"] is True
    assert "gnomad_outside_capture_region" not in out["inside"]
    # Both are correctly poorly covered; the flag is what separates them.
    assert out["outside"]["gnomad_site_well_covered"] is False
    assert out["inside"]["gnomad_site_well_covered"] is False


def test_outside_the_capture_region_the_genome_measurement_wins(tmp_path):
    """The exome AN at an untargeted site says what was captured, not what could
    be called. A deep intronic site reaches a fraction of the exome callset and
    nearly all of the genome one; reading the exome figure there makes PM2 withhold
    over coverage on a site the genomes cover almost completely."""
    source = _build_both(tmp_path)
    out = source.annotate([locus("intronic", 11719)])

    # Exome AN 200,000 of 1,000,000 is 0.2; genome AN 99,000 of 100,000 is 0.99.
    assert out["intronic"]["gnomad_outside_capture_region"] is True
    assert out["intronic"]["gnomad_callable_fraction"] == 0.99
    assert out["intronic"]["gnomad_site_well_covered"] is True


def test_inside_the_capture_region_the_exome_measurement_still_wins(tmp_path):
    """Unchanged where the site was actually targeted: the exome callset is an
    order of magnitude larger and a coding variant is what PM2 usually decides."""
    source = _build_both(tmp_path)
    out = source.annotate([locus("coding", 11720)])

    assert "gnomad_outside_capture_region" not in out["coding"]
    assert out["coding"]["gnomad_callable_fraction"] == 0.2


def test_a_site_the_catalog_does_not_hold_gets_no_fields_at_all(tmp_path):
    """The three-state contract: a lookup that found nothing writes nothing, so
    the absence stays distinguishable from a measured zero."""
    source = _build(tmp_path, manifest=True)
    assert source.annotate([locus("absent", 999_999)]) == {}


def _build_many(tmp_path, count):
    """`count` sites on each of two contigs. Every site is in the exome catalog and
    every fifth is flagged outside its capture region; every third is missing from
    the genome catalog. That gives the merge exome-only sites, sites in both, and
    untargeted sites to get wrong."""
    root = tmp_path / "v1"
    directory = root / "projected" / "gnomad_an"
    directory.mkdir(parents=True)

    exomes, genomes = [], []
    for contig in ("chr1", "chr2"):
        for i in range(count):
            pos = 10_000 + i * 7
            outside = "true" if i % 5 == 0 else "false"
            exomes.append((contig, pos, (i * 9_973) % MEASURED_MAX, outside, outside))
            if i % 3:
                genomes.append((contig, pos, (i * 811) % GENOME_MAX))

    for dataset, rows, maximum in (("exomes", exomes, MEASURED_MAX),
                                   ("genomes", genomes, GENOME_MAX)):
        plain = directory / f"{dataset}.an.tsv"
        plain.write_text("".join("\t".join(str(c) for c in row) + "\n" for row in rows))
        subprocess.run(["bgzip", "-f", str(plain)], check=True)
        packed = directory / f"{dataset}.an.tsv.bgz"
        (directory / f"{dataset}.an.tsv.gz").rename(packed)
        subprocess.run(["tabix", "-f", "-s1", "-b2", "-e2", str(packed)], check=True)
        (directory / f"{dataset}.an.manifest.json").write_text(json.dumps(
            {"dataset": dataset, "rows": len(rows), "max_an": maximum}
        ))
    return root


def test_splitting_the_lookup_across_processes_changes_nothing(tmp_path):
    """The two datasets and their chunks of positions run concurrently. The answer
    must be the one a single process per dataset gives, site for site, including
    the sites neither catalog holds."""
    root = _build_many(tmp_path, 40)
    loci = [{"key": f"{c}:{p}", "chrom": c, "pos": p, "ref": "A", "alt": "T"}
            for c in ("chr1", "chr2") for p in range(10_000, 10_000 + 45 * 7, 7)]

    serial = CallabilitySource(_Catalogs(root), workers=1)
    split = CallabilitySource(_Catalogs(root), workers=4)
    split.MIN_CHUNK = 5
    regions = sorted({(l["chrom"], l["pos"]) for l in loci})
    assert len(split._split(regions)) == 4, "the fixture must actually be split"

    expected = serial.annotate(loci)
    assert len(expected) == 80, "40 held sites per contig; the other 5 are absent"
    assert split.annotate(loci) == expected


def test_a_failed_lookup_fails_the_source(tmp_path, monkeypatch):
    """Raised rather than logged, so the batch annotator reports the source as
    failed for the batch. Carrying on would leave sites blank while the source
    claimed success, and with the lookup split into chunks, only some of them."""
    source = _build(tmp_path, manifest=True)
    monkeypatch.setattr(binaries, "resolve", lambda name: "false")

    with pytest.raises(RuntimeError, match="tabix failed on exomes"):
        source.annotate([locus("any", 11721)])
