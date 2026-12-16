"""Assert the splice-region annotation is the one the published cascade filters on.

`newgs_snv` pass 3 screens synonymous and splice-region variants within 15 bp of a
junction. Three separate things had to be true for that to work, and none of them
were:

  * ANNOVAR's default splicing window is 2 bp, so nothing beyond 2 was ever typed
    `splicing` and `distance_splice_junction <= 15` could not match
  * ANNOVAR will not call an *exonic* variant splicing at any threshold without
    `--exonicsplicing` — so a synonymous SNV on a junction, the exact class pass 3
    exists for, came back plain `exonic`
  * even typed `exonic;splicing`, ANNOVAR writes the detail column as bare gene
    names (`ATP13A2;ATP13A2`) with no HGVS, so there is no offset to read and the
    distance has to be measured against refGene

The live tests are the ones that would have caught all three; they need a real
ANNOVAR and are skipped without one. The hermetic tests hold the parsing to the
shapes ANNOVAR actually emitted, recorded from that same install.

The locus throughout is ATP13A2 exon 19, chr1:16992009-16992129 (1-based
inclusive) on the minus strand, taken from the refGene fixture beside this file.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.sources.consequence import SPLICING_THRESHOLD, ConsequenceSource  # noqa: E402
from variants.sources.exon_edges import ExonEdges, distance_to_span  # noqa: E402

FIXTURE = Path(__file__).parent / "fixtures" / "refgene_two_genes.txt"

EXON19_START = 16992009
EXON19_END = 16992129


class _Catalogs:
    """An ANNOVAR root holding only the refGene table, which is all the parsing
    path touches."""

    def __init__(self, root: Path) -> None:
        self.annovar_root = root

    def report(self):
        return []


@pytest.fixture
def annovar_root(tmp_path: Path) -> Path:
    humandb = tmp_path / "humandb"
    humandb.mkdir()
    (humandb / "hg38_refGeneWithVer.txt").write_bytes(FIXTURE.read_bytes())
    return tmp_path


@pytest.fixture
def source(annovar_root: Path) -> ConsequenceSource:
    return ConsequenceSource(_Catalogs(annovar_root))


def variant_function(tmp_path: Path, rows: list[list[str]]) -> Path:
    """A `.variant_function` file: region, detail, chr, start, end, ref, alt, key."""
    path = tmp_path / "out.variant_function"
    path.write_text("".join("\t".join(row) + "\n" for row in rows))
    return path


# --- the span arithmetic -----------------------------------------------------

def test_the_base_inside_and_the_base_outside_are_both_one():
    """ANNOVAR's convention, established by bisecting a real exon rather than
    assumed: at --splicing_threshold 15 it admits offsets 1..15 on the intronic
    side and the first 15 bases of the exon on the other. A distance measured on a
    different convention would disagree with the call it is supposed to explain,
    at the boundary, which is where every one of these variants sits."""
    assert distance_to_span(100, 200, 99) == 1     # first base outside, left
    assert distance_to_span(100, 200, 100) == 1    # first base inside, left
    assert distance_to_span(100, 200, 200) == 1    # first base inside, right
    assert distance_to_span(100, 200, 201) == 1    # first base outside, right
    assert distance_to_span(100, 200, 114) == 15
    assert distance_to_span(100, 200, 115) == 16
    assert distance_to_span(100, 200, 85) == 15
    assert distance_to_span(100, 200, 149) == 50   # mid-exon, nearer the left edge


def test_exon_edges_reads_ucsc_coordinates_as_vcf_positions():
    """refGene exonStarts are 0-based half-open and exonEnds 1-based inclusive. Off
    by one here shifts every splice distance by one base in one direction only,
    which is invisible in aggregate and wrong at the threshold."""
    edges = ExonEdges(FIXTURE)
    edges.warm({"ATP13A2"})

    assert edges.distance("chr1", EXON19_START, EXON19_START, ["ATP13A2"]) == 1
    assert edges.distance("chr1", EXON19_END, EXON19_END, ["ATP13A2"]) == 1
    assert edges.distance("chr1", EXON19_START - 1, EXON19_START - 1, ["ATP13A2"]) == 1


def test_a_gene_on_another_contig_is_not_measured_against():
    """Gene symbols recur on alt haplotypes and across the pseudoautosomal regions.
    Measuring a chr1 variant against a chr1_alt copy of its own gene would return a
    number that is real arithmetic on the wrong sequence."""
    edges = ExonEdges(FIXTURE)
    edges.warm({"ATP13A2"})

    assert edges.distance("chr7", EXON19_START, EXON19_START, ["ATP13A2"]) is None


def test_a_gene_refgene_does_not_carry_is_cached_as_absent():
    """Otherwise every batch mentioning it rescans 25 MB to learn the same
    nothing."""
    edges = ExonEdges(FIXTURE)
    edges.warm({"NOT_A_GENE"})

    assert edges.distance("chr1", 1000, 1000, ["NOT_A_GENE"]) is None
    edges.path = Path("/nonexistent")           # a second warm must not read again
    edges.warm({"NOT_A_GENE"})


# --- the detail column -------------------------------------------------------

def test_gene_symbol_survives_annovars_semicolon_join(source, tmp_path):
    """`exonic;splicing` details read `ATP13A2;ATP13A2`. Splitting on `(` alone
    reported a gene named `ATP13A2;ATP13A2`, which matches no panel, no gene
    evidence record and no ClinGen dosage entry. Rare before --exonicsplicing;
    the normal case after it."""
    path = variant_function(tmp_path, [
        ["exonic;splicing", "ATP13A2;ATP13A2", "chr1", "16992020", "16992020", "A", "G", "k1"],
    ])

    assert source._parse_variant_function(path)["k1"]["gene_symbol"] == "ATP13A2"


def test_two_different_genes_report_the_first_and_measure_against_both(source, tmp_path):
    """A variant exonic in one gene and splicing in its neighbour. ANNOVAR typed it
    splicing because *some* transcript was in range, so the distance is the minimum
    over both, the same rule it applied."""
    path = variant_function(tmp_path, [
        ["exonic;splicing", "SDHB;ATP13A2", "chr1", "16992020", "16992020", "A", "G", "k1"],
    ])
    parsed = source._parse_variant_function(path)["k1"]

    assert parsed["gene_symbol"] == "SDHB"
    assert parsed["distance_splice_junction"] == 12


def test_intergenic_detail_is_still_an_absence_not_a_gene_called_none(source, tmp_path):
    path = variant_function(tmp_path, [
        ["intergenic", "NONE(dist=NONE),SDHB(dist=32450)", "chr1", "100", "100", "A", "G", "k1"],
    ])
    parsed = source._parse_variant_function(path)["k1"]

    assert "gene_symbol" not in parsed
    assert parsed["distance_nearest_gene"] == 32450
    assert "distance_splice_junction" not in parsed


# --- the two sides of a junction --------------------------------------------

def test_the_intronic_side_is_read_from_annovars_own_offset(source, tmp_path):
    """Recorded from the real run: 12 bases into the intron, at threshold 15."""
    path = variant_function(tmp_path, [
        ["splicing",
         "ATP13A2(NM_022089.4:exon19:c.2126+12T>C,NM_001141973.3:exon19:c.2111+12T>C)",
         "chr1", "16991997", "16991997", "A", "G", "k1"],
    ])

    assert source._parse_variant_function(path)["k1"]["distance_splice_junction"] == 12


def test_the_exonic_side_is_measured_because_annovar_reports_no_offset(source, tmp_path):
    """The defect this file exists for. Pass 3's synonymous branch needs a distance
    for a variant inside an exon, and ANNOVAR supplies none — so before this it was
    absent, the predicate never matched, and the pass reported nothing while
    looking like it had run."""
    path = variant_function(tmp_path, [
        ["exonic;splicing", "ATP13A2;ATP13A2", "chr1", "16992020", "16992020", "A", "G", "k1"],
    ])

    assert source._parse_variant_function(path)["k1"]["distance_splice_junction"] == 12


def test_a_plain_exonic_variant_gets_no_splice_distance(source, tmp_path):
    """Absent, not zero and not some large number. The field is only meaningful
    where ANNOVAR called splicing, and a value here would put mid-exon variants
    inside a `<= 15` window."""
    path = variant_function(tmp_path, [
        ["exonic", "ATP13A2", "chr1", "16992060", "16992060", "A", "G", "k1"],
    ])

    assert "distance_splice_junction" not in source._parse_variant_function(path)["k1"]


def test_an_indel_is_scored_by_the_end_that_reaches_the_junction(source, tmp_path):
    """A deletion spanning into the exon from mid-exon is a splicing variant
    because of where it ends, not where it starts."""
    path = variant_function(tmp_path, [
        ["exonic;splicing", "ATP13A2;ATP13A2", "chr1", "16992040", "16992120",
         "A", "-", "k1"],
    ])

    assert source._parse_variant_function(path)["k1"]["distance_splice_junction"] == 10


def test_an_unreadable_refgene_costs_the_distance_and_nothing_else(tmp_path):
    """typeseq, effect and gene_symbol are this source's job; the distance is an
    enrichment on top. Failing the batch would trade three fields to lose one."""
    (tmp_path / "humandb").mkdir()
    source = ConsequenceSource(_Catalogs(tmp_path))
    path = variant_function(tmp_path, [
        ["exonic;splicing", "ATP13A2;ATP13A2", "chr1", "16992020", "16992020", "A", "G", "k1"],
    ])
    parsed = source._parse_variant_function(path)["k1"]

    assert parsed["typeseq"] == "exonic;splicing"
    assert parsed["gene_symbol"] == "ATP13A2"
    assert "distance_splice_junction" not in parsed


# --- the receipt -------------------------------------------------------------

def test_the_window_is_recorded_on_the_receipt(source):
    """A run annotated at 2 bp and one annotated at 15 bp do not carry the same
    field, and nothing else in the response would say which it was."""
    assert source.receipt == {"splicing_threshold": 15, "exonic_splicing": True}
    assert SPLICING_THRESHOLD == 15


def test_a_source_receipt_cannot_overwrite_the_outcomes_own_keys():
    """The three-state contract lives in `status` and `fields`. A source naming
    either in its receipt would rewrite it from the inside."""
    from variants.annotate import SourceOutcome

    out = SourceOutcome("x", "unavailable", ["f"], reason="gone",
                        extra={"status": "ok", "fields": [], "splicing_threshold": 15}).to_json()

    assert out["status"] == "unavailable"
    assert out["fields"] == ["f"]
    assert out["splicing_threshold"] == 15


# --- against the real ANNOVAR ------------------------------------------------

ANNOVAR_ROOT = Path(os.environ.get("ANNOVAR_ROOT", "/nonexistent"))
live = pytest.mark.skipif(
    not (ANNOVAR_ROOT / "annotate_variation.pl").exists()
    or not (ANNOVAR_ROOT / "humandb" / "hg38_refGeneWithVer.txt").exists(),
    reason="set ANNOVAR_ROOT to a real hg38 ANNOVAR install",
)


class _LiveCatalogs:
    def __init__(self) -> None:
        self.annovar_root = ANNOVAR_ROOT

    def report(self):
        from variants.catalogs import SourceStatus
        return [SourceStatus("consequence", True, "live", ANNOVAR_ROOT)]


def _annotate(loci: dict[str, int], threshold: int = SPLICING_THRESHOLD):
    """{key: pos} through the real ANNOVAR, keyed the way Rails keys it."""
    source = ConsequenceSource(_LiveCatalogs(), splicing_threshold=threshold)
    return source.annotate([
        {"key": key, "chrom": "chr1", "pos": pos, "ref": "T", "alt": "C"}
        for key, pos in loci.items()
    ])


@live
def test_live_the_published_window_reaches_fifteen_bases():
    """The intronic side. At ANNOVAR's default this variant is `intronic` with no
    distance at all, and `distance_splice_junction <= 15` matches nothing."""
    got = _annotate({"i12": EXON19_START - 12})

    assert got["i12"]["typeseq"] == "splicing"
    assert got["i12"]["distance_splice_junction"] == 12
    assert got["i12"]["gene_symbol"] == "ATP13A2"


@live
def test_live_the_default_window_would_not_have():
    """The same locus at ANNOVAR's default, which is what this pipeline ran until
    now. Asserted rather than described, because it is the whole claim."""
    got = _annotate({"i12": EXON19_START - 12}, threshold=2)

    assert got["i12"]["typeseq"] == "intronic"
    assert "distance_splice_junction" not in got["i12"]


@live
def test_live_an_exonic_variant_near_a_junction_is_typed_and_measured():
    """The class pass 3 was written for. Without --exonicsplicing ANNOVAR types
    this plain `exonic`; with it the type is right but the detail column carries no
    offset, so the distance is measured against refGene."""
    got = _annotate({"e12": EXON19_START + 11})

    assert got["e12"]["typeseq"] == "exonic;splicing"
    assert got["e12"]["distance_splice_junction"] == 12
    assert got["e12"]["gene_symbol"] == "ATP13A2"


@live
def test_live_beyond_the_window_is_left_alone_on_both_sides():
    """The window has to end somewhere, or pass 3 admits every intronic variant in
    the genome."""
    got = _annotate({
        "i16": EXON19_START - 16,
        "e16": EXON19_START + 15,
    })

    assert got["i16"]["typeseq"] == "intronic"
    assert "distance_splice_junction" not in got["i16"]
    assert got["e16"]["typeseq"] == "exonic"
    assert "distance_splice_junction" not in got["e16"]
