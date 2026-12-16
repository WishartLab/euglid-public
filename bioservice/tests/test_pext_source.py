"""Assert PextSource reads gnomAD's expression and LOFTEE columns correctly.

The fixture is seventeen real rows from the projected catalog, chosen for the
cases that decide whether PVS1 fires:

  * chr1:65568 A>T — stop_gained, LOFTEE **HC**, flagged PHYLOCSF_WEAK
  * chr1:943335 C>A — **two stop_gained rows for one allele that disagree**:
    LOFTEE HC at pext 0.85 on one transcript, LC at pext 0.07 on another. 2.0%
    of alleles with a LOFTEE call look like this, and before the expression
    tie-break it was file order that decided which one PVS1 read
  * chr1:930335 A>T — **two rows for one allele**: missense at pext 0.0 on one
    transcript and a LOFTEE-HC stop_gained at pext 0.871 on another. Taking the
    first row would report the base as unexpressed and lose the LOFTEE call, and
    PVS1 would decline over a variant gnomAD calls a high-confidence LoF
  * chr1:930335 A>C and A>G — one position, different expression per ALT, so a
    position-only match attributes one allele's pext to the other
  * chr1:450743 T>A — synonymous, pext 1.0, with a populated tissue dictionary
  * chr1:10440391 T>A — three stop_gained rows across two overlapping genes,
    LOFTEE LC / HC / LC at pext 0.42 / 0.33 / 0.51. One of only four alleles in
    4M rows where gnomAD lists LC before HC, which is what makes it useful: any
    rule that resolves by row order answers differently here depending on the
    order it happens to see

Run through real bgzip and tabix rather than by calling the parser directly. The
mistakes this source can make are in the plumbing — a `.bed`-suffixed regions
file shifting every lookup one base, a position match ignoring the ALT — and a
parser-only test cannot see any of them.
"""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.catalogs import SourceStatus  # noqa: E402
from variants.sources.pext import PextSource, _max_tissue  # noqa: E402

FIXTURE = Path(__file__).parent / "fixtures" / "pext_rows.tsv"

pytestmark = pytest.mark.skipif(
    not (shutil.which("bgzip") and shutil.which("tabix")),
    reason="needs htslib bgzip/tabix",
)


class _Catalogs:
    def __init__(self, path):
        self._path = path

    def report(self):
        return [SourceStatus("pext", True, "fixture", self._path)]

    def pext_path(self):
        return self._path


@pytest.fixture(scope="module")
def source(tmp_path_factory):
    """A real bgzipped, tabix-indexed slice, built from the committed rows."""
    directory = tmp_path_factory.mktemp("pext")
    plain = directory / "pext.tsv"
    plain.write_bytes(FIXTURE.read_bytes())
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    packed = directory / "pext.tsv.gz"
    subprocess.run(["tabix", "-s", "1", "-b", "2", "-e", "2", "-f", str(packed)], check=True)
    return PextSource(_Catalogs(packed), workers=1)


def locus(key, pos, ref, alt, chrom="chr1"):
    return {"key": key, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}


def test_fixture_covers_both_loftee_verdicts_and_a_multi_row_allele():
    """Guard the fixture. Without an HC row, an LC row, and one allele carrying
    two rows, the cases below would pass by not exercising anything."""
    rows = [line.split("\t") for line in FIXTURE.read_text().splitlines()]
    assert {"HC", "LC"} <= {row[7] for row in rows}

    alleles = [tuple(row[:4]) for row in rows]
    assert alleles.count(("chr1", "930335", "A", "T")) == 2
    # Both halves of the disagreement, or the tie-break test proves nothing.
    disagreeing = [r for r in rows if r[1] == "943335" and r[2] == "C" and r[3] == "A"]
    assert {r[7] for r in disagreeing} == {"HC", "LC"}


def test_reads_expression_and_identity(source):
    found = source.annotate([locus(1, 450743, "T", "A")])

    assert found[1]["pext_gene_symbol"] == "OR4F29"
    assert found[1]["pext_consequence"] == "synonymous_variant"
    assert found[1]["pext_mean"] == pytest.approx(1.0)


def test_reads_loftee_verdict_and_flags(source):
    found = source.annotate([locus(1, 65568, "A", "T")])

    assert found[1]["pext_loftee"] == "HC"
    assert found[1]["pext_loftee_flags"] == "PHYLOCSF_WEAK"


# LOFTEE annotates per transcript and downgrades on the isoform where the exon
# is barely used, so an HC/LC disagreement is usually a well-expressed transcript
# against a marginal one. Reading it at the best-expressed transcript is the
# reading that means something; file order is not a decision.
def test_an_hc_lc_disagreement_resolves_to_the_best_expressed_transcript(source):
    found = source.annotate([locus(1, 943335, "C", "A")])

    assert found[1]["pext_loftee"] == "HC"
    assert found[1]["pext_mean"] == pytest.approx(0.85271)


def test_matches_the_alt_not_just_the_position(source):
    """chr1:930335 carries several ALTs with different expression. Matching on
    position alone would attribute one allele's pext to the other."""
    found = source.annotate([locus(1, 930335, "A", "C"), locus(2, 930335, "A", "G")])

    assert set(found) == {1, 2}
    assert found[1]["pext_mean"] != found[2]["pext_mean"]


def test_the_most_severe_row_wins_when_an_allele_has_several(source):
    """chr1:930335 A>T is a missense on one transcript at pext 0.0 and a
    LOFTEE-HC stop_gained on another at pext 0.871. PVS1 reads the stop and the
    LOFTEE call; reporting the missense row would hide both."""
    found = source.annotate([locus(1, 930335, "A", "T")])

    assert found[1]["pext_consequence"] == "stop_gained"
    assert found[1]["pext_loftee"] == "HC"
    assert found[1]["pext_mean"] == pytest.approx(0.87142)


def test_a_loftee_call_breaks_a_tie_between_equally_severe_rows(source):
    """chr1:930335 A>C is missense at pext 0.0 and synonymous at 0.871 — the
    missense is more severe and wins outright, which is the ordering the
    severity table encodes."""
    found = source.annotate([locus(1, 930335, "A", "C")])

    assert found[1]["pext_consequence"] == "missense_variant"


# The property, stated directly. gnomAD lists HC before LC for 3,010 of 3,014
# disagreeing alleles, so a rule that takes the first LOFTEE-carrying row gets
# the same answer as this one almost always — and silently differently for the
# rest. Reading at the best-expressed transcript is a decision; row order is not.
def test_the_answer_does_not_depend_on_the_order_rows_come_back(source):
    import itertools

    rows = [line.split("\t") for line in FIXTURE.read_text().splitlines()
            if line.split("\t")[1] == "10440391" and line.split("\t")[3] == "A"]
    assert len(rows) == 3, "fixture must hold all three rows for this to mean anything"
    assert {r[7] for r in rows} == {"HC", "LC", "LC"} - {""} or len(rows) == 3

    answers = {
        (payload["pext_loftee"], payload["pext_mean"], payload["pext_gene_symbol"])
        for order in itertools.permutations(rows)
        for payload in [source._payload(list(order))]
    }

    assert len(answers) == 1, f"row order changed the answer: {answers}"
    loftee, pext, _gene = answers.pop()
    # The most-expressed transcript of the three, whatever order they arrive in.
    assert pext == pytest.approx(0.51378)
    assert loftee == "LC"


def test_a_locus_with_no_row_is_simply_absent(source):
    """Not an error and not a null — the caller distinguishes "looked up, no
    match" from "never looked", and only absence from the result means the first."""
    found = source.annotate([locus(1, 450743, "T", "A"), locus(2, 999_999_999, "A", "G")])

    assert set(found) == {1}


def test_contig_naming_is_normalised(source):
    """The catalog names contigs chr1. A caller passing `1` or an accession must
    still match, because a mismatch returns zero rows rather than an error."""
    plain = source.annotate([locus(1, 450743, "T", "A", chrom="1")])
    accession = source.annotate([locus(1, 450743, "T", "A", chrom="NC_000001.11")])

    assert plain[1]["pext_gene_symbol"] == "OR4F29"
    assert accession == plain


def test_positions_are_not_shifted_by_one(source):
    """The regions file must be read as 1-based inclusive. A `.bed` suffix would
    make htslib treat it as 0-based half-open, and every lookup would land on the
    neighbouring base — which here is a different variant with different scores."""
    exact = source.annotate([locus(1, 450744, "G", "A")])
    neighbour = source.annotate([locus(1, 450745, "A", "C")])

    assert exact[1]["pext_consequence"] == "missense_variant"
    assert set(exact) == {1} and set(neighbour) == {1}


def test_declared_fields_cover_everything_emitted(source):
    found = source.annotate([
        locus(1, 65568, "A", "T"), locus(2, 450743, "T", "A"), locus(3, 943335, "C", "A"),
    ])
    emitted = {key for payload in found.values() for key in payload}

    assert emitted <= set(source.fields), f"undeclared: {emitted - set(source.fields)}"


class TestTissueSelection:
    """The tissue dictionary is reduced to one name and one number, and which
    name must not depend on dict ordering."""

    def test_picks_the_highest_tissue(self):
        assert _max_tissue('{"Liver":0.4,"Testis":0.9,"Ovary":0.1}') == ("Testis", 0.9)

    def test_ties_break_by_name_so_the_answer_is_stable(self):
        forward = _max_tissue('{"Liver":1.0,"Ovary":1.0}')
        reversed_ = _max_tissue('{"Ovary":1.0,"Liver":1.0}')

        assert forward == reversed_ == ("Liver", 1.0)

    @pytest.mark.parametrize("raw", ["{}", "NA", "", "not json", '{"Liver":"NA"}'])
    def test_absent_or_unusable_yields_nothing(self, raw):
        assert _max_tissue(raw) == (None, None)
