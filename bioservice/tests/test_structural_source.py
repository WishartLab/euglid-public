"""Assert StructuralSource matches copy-number calls the way CNV analysis means.

Every number here is chosen so that each way of getting the geometry wrong
produces a *different* wrong answer. The catalogs all overlap the same query
region, and they disagree: the record that would be picked up by ignoring
direction reports 0.9, the one picked up by ignoring the reciprocal threshold
reports 0.99, the one picked up by reading the combined frequency instead of the
per-direction one reports 0.03. Asserting a single expected value therefore
distinguishes between them, which a fixture where everything agrees cannot.

The fixture rows are byte-shaped like the real catalogs — same column order, same
vocabulary in the kind column, same payload keys — because the point of the
per-source vocabularies is that they differ, and a fixture that normalised them
would test nothing. `test_the_real_catalogs_still_speak_the_vocabulary_we_map`
holds that correspondence to the files on disk.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.catalogs import Catalogs, SourceStatus  # noqa: E402
from variants.sources.structural import (  # noqa: E402
    CASE_GENE_LIMIT,
    CATALOGS,
    DETAIL_LIMIT,
    StructuralSource,
    _classify_significance,
    _overlapping,
)

pytestmark = pytest.mark.skipif(
    not (shutil.which("bgzip") and shutil.which("tabix")),
    reason="needs htslib bgzip/tabix",
)

# The query every fixture row is positioned against: chr1:1,000,001-1,100,000,
# 100,000 bp, a deletion. Round so the reciprocal arithmetic below is legible.
QUERY_START = 1_000_001
QUERY_END = 1_100_000
QUERY_LENGTH = 100_000

# BED is 0-based half-open, so the row covering exactly the query starts one
# before it. Writing this out once keeps the fixture rows readable.
BED_START = QUERY_START - 1


def row(start, end, ident, kind, frequency, payload):
    return "\t".join([
        "chr1", str(start), str(end), ident, kind,
        "." if frequency is None else str(frequency), json.dumps(payload),
    ])


ROWS = {
    # gnomAD SV: DEL/DUP/CNV plus the breakend and insertion classes that must
    # never match a deletion on position alone. Frequency is column 6.
    "gnomad_sv": [
        row(BED_START, QUERY_END, "gsv_del", "DEL", 0.0123, {"ac": "10", "an": "1000"}),
        row(BED_START, QUERY_END, "gsv_dup", "DUP", 0.4, {"ac": "400", "an": "1000"}),
        row(BED_START, QUERY_END, "gsv_bnd", "BND", 0.9, {"ac": "900", "an": "1000"}),
        # Exactly half the query's length: reciprocal 0.5, which the threshold admits.
        row(BED_START, 1_050_000, "gsv_half", "DEL", 0.05, {"ac": "50", "an": "1000"}),
        # One base shorter: reciprocal 0.49999, which it does not.
        row(BED_START, 1_049_999, "gsv_under", "DEL", 0.99, {"ac": "990", "an": "1000"}),
        # Four times the length: reciprocal 0.25, and also outside the length window.
        row(900_000, 1_300_000, "gsv_big", "DEL", 0.995, {"ac": "995", "an": "1000"}),
        # Half the query's length and hanging off its right end, overlapping it by
        # 25 kb. Inside the length window, so this is the one record whose verdict
        # depends on which event the shared bases are measured against: a quarter
        # of the query, but half of itself.
        row(1_075_000, 1_125_000, "gsv_offset", "DEL", 0.77, {"ac": "770", "an": "1000"}),
    ],
    # gnomAD exome CNV states DEL/DUP only.
    "gnomad_exome_cnv": [
        row(BED_START, QUERY_END, "variant_is_1__DEL", "DEL", 1.2e-05,
            {"genes": "FOO", "sample_count": "3", "sample_number": "250000"}),
    ],
    # DGV's raw calls carry counts, not a frequency, and count gains and losses
    # separately. dgv_gain is common as a duplication and rare as a deletion.
    "dgv_variants": [
        row(BED_START, QUERY_END, "dgv_gain", "duplication", None,
            {"reference": "Perry_et_al_2008", "samplesize": "100",
             "observedgains": "25", "observedlosses": "90"}),
        row(BED_START, QUERY_END, "dgv_both", "gain+loss", None,
            {"reference": "Conrad_et_al_2009", "samplesize": "200",
             "observedgains": "50", "observedlosses": "4"}),
        row(BED_START, QUERY_END, "dgv_loss", "deletion", None,
            {"reference": "Sudmant_et_al_2013", "samplesize": "1000",
             "observedgains": "0", "observedlosses": "3"}),
        row(BED_START, QUERY_END, "dgv_alu", "alu insertion", None,
            {"reference": "Wenger_et_al_2019", "samplesize": "10",
             "observedgains": "9", "observedlosses": "9"}),
        # A single-genome study that saw it. One of one is not 100% of anything,
        # and the real catalog's copy of this study is Genome in a Bottle, whose
        # one sample is HG002 — the genome most likely to be under analysis.
        row(BED_START, QUERY_END, "dgv_tiny", "deletion", None,
            {"reference": "Genome_in_a_Bottle", "samplesize": "1",
             "observedgains": "0", "observedlosses": "1"}),
        # Observations, not carriers: a count above the cohort is not a proportion.
        row(BED_START, QUERY_END, "dgv_over", "deletion", None,
            {"reference": "Overcount_et_al_2020", "samplesize": "200",
             "observedgains": "0", "observedlosses": "400"}),
    ],
    "dgv_gold": [
        row(BED_START, QUERY_END, "gssvL1", "loss", 0.037,
            {"num_variants": "12", "num_studies": "2", "Studies": "Perry2008"}),
    ],
    # DECIPHER encodes direction as a signed integer and states both frequencies.
    "decipher_population_cnv": [
        row(BED_START, QUERY_END, "7", "-1", 0.0042,
            {"deletion_frequency": "0.0042", "duplication_frequency": "0",
             "sample_size": "845", "study": "DDD"}),
        row(BED_START, QUERY_END, "8", "0", 0.03,
            {"deletion_frequency": "0.01", "duplication_frequency": "0.02",
             "sample_size": "845", "study": "DDD"}),
        row(BED_START, QUERY_END, "9", "1", 0.6,
            {"deletion_frequency": "0", "duplication_frequency": "0.6",
             "sample_size": "40", "study": "42M calls"}),
    ],
    # The affected side. No frequency: these are laboratory submissions.
    "clinvar_sv": [
        row(BED_START, QUERY_END, "nssv_path", "loss", None,
            {"clnsig": "Pathogenic", "clnacc": "RCV1,VCV1", "source": "ClinVar",
             "imprecise": True, "cipos": ".,0"}),
        row(BED_START, QUERY_END, "nssv_vus", "loss", None,
            {"clnsig": "Uncertain significance", "clnacc": "RCV2"}),
        row(BED_START, QUERY_END, "nssv_gain", "gain", None,
            {"clnsig": "Pathogenic", "clnacc": "RCV3"}),
        # Section 4's records, read on plain overlap. Every one is outside the
        # reciprocal window for the 100 kb query, so none can change the
        # reciprocal fields above, and each is a different way to be a candidate
        # or not to be one.
        #
        # 12 kb over WHOLLY, inside the call: same size or smaller, likely
        # pathogenic, approximate bounds.
        row(1_019_000, 1_031_000, "nssv_small", "loss", None,
            {"clnsig": "Likely pathogenic", "clnacc": "RCV4,VCV4", "imprecise": True}),
        # 2 kb, pathogenic, also inside. Further from the call's size than
        # nssv_small and still listed before it: classification outranks size.
        row(1_021_000, 1_023_000, "nssv_tiny", "loss", None,
            {"clnsig": "Pathogenic", "clnacc": "RCV7"}),
        # 400 kb containing the call: larger, so not informative, and listed last.
        row(900_000, 1_300_000, "nssv_large", "loss", None,
            {"clnsig": "Pathogenic", "clnacc": "RCV5"}),
        # Hanging off the right end over EDGE.
        row(1_095_000, 1_400_000, "nssv_partial", "loss", None,
            {"clnsig": "Pathogenic", "clnacc": "VCV6"}),
        # Pathogenic and inside the call, but of unstated direction: it does not
        # say whether the genes were lost or gained.
        row(1_040_000, 1_045_000, "nssv_unstated", "both", None,
            {"clnsig": "Pathogenic", "clnacc": "RCV8"}),
        # Inside the call and uncertain: not an affected individual's causal CNV.
        row(1_050_000, 1_052_000, "nssv_small_vus", "loss", None,
            {"clnsig": "Uncertain significance", "clnacc": "RCV9"}),
        # Inside a call at 4 Mb but beside its only gene, not over it.
        row(4_050_000, 4_060_000, "nssv_beside", "loss", None,
            {"clnsig": "Pathogenic", "clnacc": "RCV10"}),
        # 20 kb over FILLER00-FILLER19, to make the shared-gene cap real.
        row(2_000_000, 2_020_000, "nssv_fill_wide", "loss", None,
            {"clnsig": "Pathogenic", "clnacc": "RCV11"}),
    ] + [
        # One pathogenic deletion in each FILLER gene, to make the case cap real.
        row(2_000_100 + i * 1_000, 2_000_400 + i * 1_000, f"nssv_fill{i:02d}", "loss", None,
            {"clnsig": "Pathogenic", "clnacc": f"RCV1{i:02d}"})
        for i in range(30)
    ],
    # The dosage map. BIGHI is 20 kb inside a 100 kb query -- 20% reciprocal
    # overlap, and the single strongest pathogenic signal in ClinGen's scoring.
    "clingen_dosage": [
        row(1_050_000, 1_070_000, "HGNC:1", "BIGHI", None,
            {"haploinsufficiency": "Sufficient Evidence for Haploinsufficiency",
             "triplosensitivity": "No Evidence for Triplosensitivity"}),
        row(500_000, 2_000_000, "ISCA-1", "1p region", None,
            {"haploinsufficiency": "Little Evidence for Haploinsufficiency",
             "triplosensitivity": "Not yet evaluated"}),
    ],
    "clingen_recurrent_cnv": [
        row(1_040_000, 1_060_000, "1q21.1 recurrent (TAR) region", "recurrent_cnv", None,
            {"item_rgb": "255,111,0"}),
    ],
    # Genes, collapsed per locus from ANNOVAR's transcript table. Column 4 is the
    # symbol; the payload's merged CDS exons are what separate an intronic
    # deletion from one that removes an exon.
    "refgene_genes": [
        # Wholly inside the query, and its exons are inside too.
        row(1_020_000, 1_030_000, "WHOLLY", "protein_coding", None,
            {"transcripts": 3, "strand": "+", "cds_exons": "1021000-1022000,1025000-1026000"}),
        # Contains the query, but its only coding exon is far outside it -- the
        # intragenic case, where a deletion sits in an intron.
        row(500_000, 2_000_000, "SPANNING", "protein_coding", None,
            {"transcripts": 8, "strand": "-", "cds_exons": "600000-601000"}),
        # Straddles the right edge, exon outside.
        row(1_090_000, 1_200_000, "EDGE", "protein_coding", None,
            {"transcripts": 1, "strand": "+", "cds_exons": "1150000-1151000"}),
        # A microRNA under the same deletion. Not an empty stretch of genome, and
        # not something section 3 counts either.
        row(1_040_000, 1_040_500, "MIR-UNDER", "non_coding", None,
            {"transcripts": 1, "strand": "+"}),
        # Wide enough that several loci in one batch sit inside it, which is what
        # makes tabix return it once per region.
        row(3_000_000, 3_500_000, "UMBRELLA", "protein_coding", None,
            {"transcripts": 4, "strand": "+", "cds_exons": "3100000-3100500"}),
        # A second, genuinely separate locus for the same symbol. The real catalog
        # has 92 of these and RNU1-1 alone has eight, so a large CNV covering two
        # copies of one gene is not hypothetical.
        row(3_600_000, 3_650_000, "UMBRELLA", "protein_coding", None,
            {"transcripts": 1, "strand": "+", "cds_exons": "3610000-3610500"}),
        # The only gene under a call at 4 Mb, which nssv_beside overlaps the call
        # without touching.
        row(4_000_000, 4_010_000, "LONELY", "protein_coding", None,
            {"transcripts": 1, "strand": "+", "cds_exons": "4001000-4002000"}),
    ] + [
        # A gene-dense region of its own, purely to make the detail cap real.
        row(2_000_000 + i * 1_000, 2_000_500 + i * 1_000, f"FILLER{i:02d}",
            "protein_coding", None,
            {"transcripts": 1, "strand": "+",
             "cds_exons": f"{2_000_100 + i * 1_000}-{2_000_400 + i * 1_000}"})
        for i in range(30)
    ],
}


class _Catalogs:
    """Stands in for Catalogs, minus the filesystem layout."""

    STRUCTURAL_CATALOGS = tuple(ROWS)

    def __init__(self, directory, present=None):
        self._directory = directory
        self._present = set(ROWS if present is None else present)

    def report(self):
        return [SourceStatus("structural", True, f"{len(self._present)} catalogs")]

    def structural_path(self, catalog):
        return self._directory / f"{catalog}.bed.bgz" if catalog in self._present else None


@pytest.fixture(scope="module")
def catalog_dir(tmp_path_factory):
    directory = tmp_path_factory.mktemp("structural")
    for name, rows in ROWS.items():
        plain = directory / f"{name}.bed"
        plain.write_text("\n".join(sorted(rows, key=lambda r: int(r.split("\t")[1]))) + "\n")
        subprocess.run(["bgzip", "-f", str(plain)], check=True)
        packed = directory / f"{name}.bed.bgz"
        (directory / f"{name}.bed.gz").rename(packed)
        subprocess.run(["tabix", "-p", "bed", "-f", str(packed)], check=True)
    return directory


@pytest.fixture(scope="module")
def source(catalog_dir):
    return StructuralSource(_Catalogs(catalog_dir), workers=2)


def cnv(key=1, kind="DEL", start=QUERY_START, end=QUERY_END, chrom="chr1"):
    return {"key": key, "chrom": chrom, "pos": start, "end_pos": end,
            "ref": "N", "alt": f"<{kind}>", "variant_class": kind}


@pytest.fixture(scope="module")
def deletion(source):
    return source.annotate([cnv()])[1]


@pytest.fixture(scope="module")
def duplication(source):
    return source.annotate([cnv(kind="DUP")])[1]


# --- the fixture itself ------------------------------------------------------


def test_the_fixture_disagrees_with_itself_on_purpose():
    """Every assertion below is a discrimination between wrong answers, which
    only works while the wrong answers differ from the right one."""
    frequencies = {r.split("\t")[3]: r.split("\t")[5] for r in ROWS["gnomad_sv"]}

    assert frequencies == {"gsv_del": "0.0123", "gsv_dup": "0.4", "gsv_bnd": "0.9",
                           "gsv_half": "0.05", "gsv_under": "0.99", "gsv_big": "0.995",
                           "gsv_offset": "0.77"}


def test_the_half_and_under_rows_really_straddle_the_threshold():
    """gsv_half is exactly 50% of the query and gsv_under is one base less. If
    either drifts, the boundary tests below stop testing a boundary."""
    assert (1_050_000 - BED_START) / QUERY_LENGTH == 0.5
    assert (1_049_999 - BED_START) / QUERY_LENGTH < 0.5


# --- direction ---------------------------------------------------------------


def test_a_deletion_does_not_match_a_duplication(deletion):
    """0.4 is gsv_dup and 0.9 is gsv_bnd. Either appearing here means position
    alone decided the match."""
    assert deletion["cnv_gnomad_sv_frequency"] == 0.05


def test_a_duplication_does_not_match_a_deletion(duplication):
    assert duplication["cnv_gnomad_sv_frequency"] == 0.4


@pytest.mark.parametrize("kind,expected", [("DEL", "loss"), ("DUP", "gain"), ("CNV", "both")])
def test_the_query_class_becomes_a_copy_number_direction(source, kind, expected):
    assert source.annotate([cnv(kind=kind)])[1]["cnv_kind"] == expected


def test_an_unspecified_cnv_matches_either_direction(source):
    """A bare <CNV> ALT is the caller declining to say which. Discarding the only
    evidence there is on the strength of an unstated direction would be worse
    than reporting both -- 0.4 is the duplication, which a loss query excludes."""
    found = source.annotate([cnv(kind="CNV")])[1]

    assert found["cnv_gnomad_sv_frequency"] == 0.4


def test_a_cohort_too_small_to_express_the_threshold_states_no_frequency(deletion):
    """dgv_tiny is one observation in one genome. Divided out it is 1.0, which
    took over the rollup for 94 of 95 calls on the first real run while gnomAD-SV,
    DGV's own gold standard and DECIPHER all agreed on about 0.3 for the same
    events. Below 100 samples a single observation already exceeds the 1% these
    filters test, so every variant a small study saw would read as common."""
    assert deletion["cnv_dgv_frequency"] == 0.02


def test_an_observed_count_above_the_cohort_is_not_a_proportion(deletion):
    """dgv_over reports 400 losses in 200 samples — observations, not carriers.
    Divided out it is 2.0."""
    assert deletion["cnv_dgv_frequency"] == 0.02
    assert deletion["cnv_population_frequency"] != 2.0


def test_a_study_too_small_to_state_a_frequency_still_counts_as_a_sighting(deletion):
    """The denominator rule removes a number, not the evidence. A single-genome
    paper cannot estimate a frequency and can still be one of thirty studies
    reporting the same event, which is what commonness looks like when no cohort
    is big enough to measure it."""
    # dgv_both, dgv_loss, dgv_tiny and dgv_over all match a loss; dgv_gain is a
    # duplication and dgv_alu is not a copy-number change.
    assert deletion["cnv_dgv_studies"] == 4


def test_dgv_gain_plus_loss_is_evidence_about_both(deletion, duplication):
    """dgv_both is 4/200 as a loss and 50/200 as a gain. Reading the wrong count
    for the direction gives 0.25 for the deletion, which is what this excludes."""
    assert deletion["cnv_dgv_frequency"] == 0.02
    assert duplication["cnv_dgv_frequency"] == 0.25


def test_decipher_decodes_its_signed_integer_direction(deletion):
    """-1 is a loss, 1 a gain, 0 both. Failing to decode drops the field
    entirely; ignoring direction reports 0.6; reading the combined column 6
    instead of the per-direction payload reports 0.03."""
    assert deletion["cnv_decipher_frequency"] == 0.01


def test_nothing_that_is_not_a_copy_number_change_matches(deletion):
    """gnomAD's BND at 0.9 and DGV's alu insertion at 0.9 both span the query
    exactly. An insertion and a deletion at one locus say nothing about each
    other."""
    assert deletion["cnv_gnomad_sv_frequency"] == 0.05
    assert deletion["cnv_dgv_frequency"] == 0.02


# --- reciprocal overlap ------------------------------------------------------


def test_exactly_half_is_a_match(deletion):
    """gsv_half at 0.05 is the 50% record. Its absence would leave 0.0123."""
    assert deletion["cnv_gnomad_sv_frequency"] == 0.05


def test_one_base_short_of_half_is_not(deletion):
    """gsv_under reports 0.99 precisely so that admitting it is visible."""
    assert deletion["cnv_gnomad_sv_frequency"] != 0.99


def test_the_shared_bases_are_measured_against_the_larger_event(deletion):
    """"Reciprocal" is the whole point: the overlap must be most of *both* events,
    not most of the smaller one. gsv_offset is a 50 kb deletion hanging off the
    end of a 100 kb one, sharing 25 kb -- half of itself and a quarter of the
    query. Measured against itself it passes at 0.5 and reports 0.77.

    It is also the only fixture record that can show this. Every other one is
    either the same length as the query, where both denominators agree, or far
    enough outside the length window that it never reaches the comparison.
    """
    assert deletion["cnv_gnomad_sv_frequency"] != 0.77


def test_a_much_larger_event_is_not_the_same_event(deletion):
    """gsv_big covers the whole query but is four times its length: a 400 kb
    deletion and a 100 kb deletion are different findings. It reports 0.995."""
    assert deletion["cnv_gnomad_sv_frequency"] != 0.995


@pytest.mark.parametrize("threshold,expected", [
    (0.5, 0.05),     # gsv_half only
    (0.3, 0.99),     # gsv_under (0.49999) admitted, gsv_big (0.25) still out
    (0.2, 0.995),    # gsv_big admitted too
])
def test_the_threshold_is_applied_rather_than_hardcoded(catalog_dir, threshold, expected):
    """Each loosening admits exactly one more record, and each of those records
    reports a distinct frequency -- so the answer says which ones were let in,
    not merely that something changed."""
    source = StructuralSource(_Catalogs(catalog_dir), workers=2, reciprocal=threshold)

    assert source.annotate([cnv()])[1]["cnv_gnomad_sv_frequency"] == expected


# --- the population rollup ---------------------------------------------------


def test_each_cohort_reports_its_own_frequency(deletion):
    assert deletion["cnv_gnomad_sv_frequency"] == 0.05
    assert deletion["cnv_gnomad_exome_frequency"] == 1.2e-05
    assert deletion["cnv_dgv_frequency"] == 0.02
    assert deletion["cnv_dgv_gold_frequency"] == 0.037
    assert deletion["cnv_decipher_frequency"] == 0.01


def test_the_rollup_is_the_highest_any_healthy_cohort_reports(deletion):
    """What a rarity filter reads. The useful reading of cohorts that disagree is
    the most common any of them thinks this is, not their mean."""
    assert deletion["cnv_population_frequency"] == 0.05
    assert deletion["cnv_population_frequency_source"] == "gnomad_sv"


def test_the_rollup_names_a_cohort_that_actually_reported_it(deletion):
    source_name = deletion["cnv_population_frequency_source"]

    assert CATALOGS[source_name]["role"] == "population"
    assert deletion[f"cnv_{'gnomad_sv' if source_name == 'gnomad_sv' else source_name}"
                    f"_frequency"] == deletion["cnv_population_frequency"]


def test_the_clinical_catalog_is_not_folded_into_the_population_rollup(deletion):
    """ClinVar SV records are affected individuals. Counting them as population
    frequency would make pathogenic evidence look like commonness."""
    # gnomAD SV 2 (del, half) + exome 1 + DGV 4 (both, loss, tiny, over)
    # + gold 1 + DECIPHER 2. A DGV record too small to state a frequency is still
    # a match — it is the number that is withheld, not the sighting.
    assert deletion["cnv_population_matches"] == 10
    assert deletion["cnv_clinvar_matches"] == 2


def test_the_gold_standard_is_called_out_separately(deletion):
    """A curated merge across studies is a much stronger benign statement than
    one supporting call in one study, and the rollup cannot express that."""
    assert deletion["cnv_benign_gold_standard"] is True


def test_a_cnv_no_healthy_cohort_reports_carries_no_frequency(source):
    """Absent, not zero. Zero would be a claim the catalogs never made."""
    found = source.annotate([cnv(start=5_000_001, end=5_100_000)])[1]

    assert "cnv_population_frequency" not in found
    assert found["cnv_population_matches"] == 0
    assert found["cnv_kind"] == "loss"


# --- the affected side -------------------------------------------------------


def test_the_strongest_classification_is_the_one_reported(deletion):
    assert deletion["cnv_clinvar_significance"] == "Pathogenic"


def test_a_pathogenic_duplication_is_not_evidence_about_a_deletion(deletion):
    """nssv_gain is Pathogenic and spans the query exactly, in the other
    direction. Two matches, not three."""
    assert deletion["cnv_clinvar_matches"] == 2
    assert [r["id"] for r in deletion["cnv_clinvar_records"]] == ["nssv_path", "nssv_vus"]


def test_each_clinvar_record_carries_what_a_reviewer_needs_to_check_it(deletion):
    best = deletion["cnv_clinvar_records"][0]

    assert best["accession"] == "RCV1,VCV1"
    assert best["significance"] == "Pathogenic"
    assert best["reciprocal"] == 1.0
    assert best["length"] == QUERY_LENGTH


def test_approximate_boundaries_are_flagged_only_when_no_precise_record_supports(deletion):
    """91.4% of nstd102 is IMPRECISE. The question a reviewer has is not whether
    any match was approximate but whether *all* of them were -- whether there is
    any precisely-bounded evidence behind the match at all. nssv_path is
    imprecise and nssv_vus is not."""
    assert deletion["cnv_clinvar_records"][0]["imprecise"] is True
    assert deletion["cnv_clinvar_imprecise"] is False


def test_a_match_supported_only_by_approximate_records_says_so(catalog_dir):
    only_imprecise = StructuralSource(
        _Catalogs(catalog_dir, present=["clinvar_sv"]), workers=1, reciprocal=1.0)
    # At 100% reciprocal only the exact-span records match, and of those only
    # nssv_path is on the loss side.
    found = only_imprecise.annotate([cnv()])[1]

    assert found["cnv_clinvar_matches"] == 2
    assert found["cnv_clinvar_imprecise"] is False


# --- section 4: affected individuals on plain overlap ---------------------------


def _case_ids(found):
    return [r["id"] for r in found.get("cnv_clinvar_case_overlaps", [])]


def test_affected_individuals_cnvs_of_any_size_over_the_same_genes_are_found(deletion):
    """The question reciprocal overlap cannot ask. nssv_small is 12 kb inside the
    100 kb call, 12% reciprocal, and is exactly the record section 4 is about;
    nssv_large contains the call at 25%. Neither is a reciprocal match, and
    both have to be here."""
    assert set(_case_ids(deletion)) == {"nssv_path", "nssv_tiny", "nssv_small",
                                        "nssv_partial", "nssv_large"}
    assert deletion["cnv_clinvar_case_overlap_count"] == 5


def test_the_reciprocal_fields_do_not_change_because_of_it(deletion):
    """Every section-4 record but nssv_path sits outside the length window. If
    the window bypass leaked into the reciprocal test, they would be counted
    here too."""
    assert deletion["cnv_clinvar_matches"] == 2
    assert [r["id"] for r in deletion["cnv_clinvar_records"]] == ["nssv_path", "nssv_vus"]


def test_same_size_or_smaller_first_then_classification_then_size(deletion):
    """nssv_tiny (pathogenic, 2 kb) before nssv_small (likely pathogenic, 12 kb):
    classification outranks closeness in size. Partial before larger, because a
    larger record is the one section 4 cannot use."""
    assert _case_ids(deletion) == ["nssv_path", "nssv_tiny", "nssv_small",
                                   "nssv_partial", "nssv_large"]


def test_each_record_says_how_it_sits_against_the_call(deletion):
    relations = {r["id"]: r["relation"] for r in deletion["cnv_clinvar_case_overlaps"]}

    # The same span counts as "the same size or smaller".
    assert relations == {"nssv_path": "within_call", "nssv_tiny": "within_call",
                         "nssv_small": "within_call", "nssv_partial": "partial",
                         "nssv_large": "contains_call"}
    assert deletion["cnv_clinvar_case_within_count"] == 3


def test_each_record_carries_what_a_curator_needs_to_check_it(deletion):
    small = next(r for r in deletion["cnv_clinvar_case_overlaps"] if r["id"] == "nssv_small")

    assert small == {
        "id": "nssv_small", "accession": "RCV4,VCV4", "significance": "Likely pathogenic",
        "kind": "loss", "start": 1_019_001, "end": 1_031_000, "length": 12_000,
        "relation": "within_call", "reciprocal": 0.12, "imprecise": True,
        "genes": ["SPANNING", "WHOLLY"], "gene_count": 2,
    }


def test_the_shared_genes_are_the_ones_both_cover(deletion):
    """EDGE is under the call and under nssv_partial and nssv_large, not under
    nssv_small. MIR-UNDER is under the call and is not protein-coding."""
    genes = {r["id"]: r["genes"] for r in deletion["cnv_clinvar_case_overlaps"]}

    assert genes["nssv_partial"] == ["EDGE", "SPANNING"]
    assert genes["nssv_large"] == ["EDGE", "SPANNING", "WHOLLY"]
    assert "EDGE" not in genes["nssv_small"]


def test_approximate_bounds_are_flagged_per_record(deletion):
    imprecise = {r["id"]: r["imprecise"] for r in deletion["cnv_clinvar_case_overlaps"]}

    assert imprecise["nssv_small"] is True
    assert imprecise["nssv_large"] is False


def test_only_pathogenic_and_likely_pathogenic_records_are_candidates(deletion):
    """nssv_vus spans the call exactly and nssv_small_vus sits inside it. An
    uncertain classification is not an affected individual's causal CNV."""
    assert "nssv_vus" not in _case_ids(deletion)
    assert "nssv_small_vus" not in _case_ids(deletion)


def test_the_direction_has_to_match(deletion, duplication):
    """nssv_gain is pathogenic and spans the call: evidence about a duplication,
    never about a deletion. nssv_unstated does not say which it was, so it is
    evidence about neither."""
    assert "nssv_gain" not in _case_ids(deletion)
    assert _case_ids(duplication) == ["nssv_gain"]
    assert duplication["cnv_clinvar_case_within_count"] == 1
    assert "nssv_unstated" not in _case_ids(deletion) + _case_ids(duplication)


def test_an_unstated_call_is_compared_with_both_directions(source):
    found = source.annotate([cnv(kind="CNV")])[1]

    assert "nssv_gain" in _case_ids(found) and "nssv_small" in _case_ids(found)
    assert "nssv_unstated" not in _case_ids(found)


def test_overlapping_the_call_without_sharing_a_gene_is_not_enough(source):
    """nssv_beside is pathogenic, a deletion, and inside the call at 4 Mb, and
    the call's only gene is LONELY, which it does not touch. The count is
    stated as 0 rather than left absent: "no affected individual's CNV covers
    these genes" is an answer."""
    found = source.annotate([cnv(start=4_000_001, end=4_100_000)])[1]

    assert found["cnv_gene_symbols"] == "LONELY"
    assert "cnv_clinvar_case_overlaps" not in found
    assert found["cnv_clinvar_case_overlap_count"] == 0
    assert found["cnv_clinvar_case_within_count"] == 0


def test_no_count_is_stated_when_a_catalog_behind_it_was_not_read(catalog_dir):
    """Without refgene_genes there are no genes to share, and 0 would be a claim
    about a catalog nobody read."""
    clinvar_only = StructuralSource(_Catalogs(catalog_dir, present=["clinvar_sv"]), workers=1)
    found = clinvar_only.annotate([cnv()])[1]

    assert "cnv_clinvar_case_overlap_count" not in found
    assert "cnv_clinvar_case_overlaps" not in found


def test_the_case_count_is_the_true_count_when_the_list_is_capped(source):
    """30 one-gene records and nssv_fill_wide under one call."""
    found = source.annotate([cnv(start=2_000_001, end=2_100_000)])[1]

    assert found["cnv_clinvar_case_overlap_count"] == 31
    assert found["cnv_clinvar_case_within_count"] == 31
    assert len(found["cnv_clinvar_case_overlaps"]) == DETAIL_LIMIT


def test_the_shared_gene_list_is_capped_and_counted(source):
    """nssv_fill_wide shares 20 FILLER genes with the call. The list a record
    carries is bounded; the count beside it is not. It is also the record
    closest in size to the call, so it leads a list of otherwise equal ones."""
    found = source.annotate([cnv(start=2_000_001, end=2_100_000)])[1]
    wide = found["cnv_clinvar_case_overlaps"][0]

    assert wide["id"] == "nssv_fill_wide"
    assert wide["gene_count"] == 20
    assert wide["genes"] == [f"FILLER{i:02d}" for i in range(CASE_GENE_LIMIT)]


@pytest.mark.parametrize("raw,expected", [
    ("Pathogenic", "pathogenic"),
    ("Pathogenic/Likely pathogenic", "pathogenic"),
    ("Pathogenic, low penetrance", "pathogenic"),
    ("Likely pathogenic", "likely_pathogenic"),
    ("Uncertain significance", "uncertain"),
    ("Conflicting classifications of pathogenicity", "conflicting"),
    ("conflicting data from submitters", "conflicting"),
    ("Likely benign", "likely_benign"),
    ("Benign/Likely benign", "likely_benign"),
    ("Benign", "benign"),
    ("not provided", "other"),
    ("", "other"),
])
def test_clinvars_classification_vocabulary_is_ranked_not_guessed(raw, expected):
    assert _classify_significance(raw) == expected


# --- the dosage map ----------------------------------------------------------


def test_a_contained_dosage_gene_is_found_despite_20_percent_overlap(deletion):
    """The case the whole dosage exemption exists for. BIGHI is 20 kb inside a
    100 kb deletion: 20% reciprocal overlap, and ClinGen section 2A's strongest
    signal. Reciprocal matching scores it as no match."""
    names = [r["name"] for r in deletion["cnv_clingen_dosage_regions"]]

    assert "BIGHI" in names
    assert deletion["cnv_clingen_haploinsufficiency"] == \
        "Sufficient Evidence for Haploinsufficiency"


def test_how_many_dosage_entries_matched_is_reported_beside_the_list(deletion):
    """The list is capped at DETAIL_LIMIT and a whole-arm deletion can cover
    hundreds of dosage-rated genes. Without the count the truncation is
    invisible, and 25 regions reads as "these are all of them"."""
    assert deletion["cnv_clingen_dosage_matches"] == 2
    assert len(deletion["cnv_clingen_dosage_regions"]) == 2


def test_the_relation_to_each_region_is_reported(deletion):
    """Containing a haploinsufficient gene entirely and clipping one end of it
    are scored differently, so the relation is evidence, not decoration."""
    relations = {r["name"]: r["relation"] for r in deletion["cnv_clingen_dosage_regions"]}

    assert relations["BIGHI"] == "contains"
    assert relations["1p region"] == "contained_by"


def test_a_partial_overlap_is_neither(source):
    found = source.annotate([cnv(start=1_060_001, end=1_160_000)])[1]
    relations = {r["name"]: r["relation"] for r in found["cnv_clingen_dosage_regions"]}

    assert relations["BIGHI"] == "partial"


def test_the_strongest_rating_under_the_cnv_wins(deletion):
    """Sufficient evidence outranks little evidence for haploinsufficiency; no
    evidence outranks not-yet-evaluated for triplosensitivity."""
    assert deletion["cnv_clingen_haploinsufficiency"] == \
        "Sufficient Evidence for Haploinsufficiency"
    assert deletion["cnv_clingen_triplosensitivity"] == "No Evidence for Triplosensitivity"


def test_recurrent_regions_are_named(deletion):
    """ClinGen's recurrent-CNV BED keeps the constant "recurrent_cnv" in the
    column where every other catalog states a type, and the region name in the
    column where they state an identifier. Reading it uniformly gave every
    recurrent region the name "recurrent_cnv", which looks exactly like data."""
    assert deletion["cnv_clingen_recurrent_regions"] == ["1q21.1 recurrent (TAR) region"]


# --- the genes under it ------------------------------------------------------


def test_the_genes_a_cnv_covers_are_reported_because_nothing_else_supplies_them(deletion):
    """The consequence engine skips symbolic ALTs, so a CNV arrives with no gene
    at all -- which is also why it can never enter compound-het detection, which
    groups on the gene symbol in the payload."""
    assert deletion["cnv_gene_symbols"] == "WHOLLY;EDGE;SPANNING"


def test_only_protein_coding_loci_are_counted(deletion):
    """ClinGen section 3 counts protein-coding genes: 0-24 scores 0, 25-34 scores
    0.45, 35+ scores 0.90. MIR-UNDER sits under the same deletion and is not one
    of them."""
    assert deletion["cnv_gene_count"] == 3
    assert deletion["cnv_noncoding_gene_count"] == 1


def test_a_non_coding_locus_is_reported_rather_than_ignored(deletion):
    """Section 1B is "contains no known functionally important elements". A
    deletion covering nothing but a microRNA is not an empty stretch of genome,
    and folding it into the protein-coding count would be just as wrong."""
    assert deletion["cnv_noncoding_gene_count"] == 1
    assert "MIR-UNDER" not in deletion["cnv_gene_symbols"].split(";")


def test_how_the_cnv_sits_against_each_gene_is_reported(deletion):
    relations = {g["symbol"]: g["relation"] for g in deletion["cnv_genes"]}

    assert relations == {"WHOLLY": "contains", "SPANNING": "contained_by", "EDGE": "partial"}


def test_wholly_contained_genes_come_first(deletion):
    """A truncated list should keep the entries that decide a score, and section
    2A turns on containment."""
    assert deletion["cnv_genes"][0]["symbol"] == "WHOLLY"


def test_a_gene_20_percent_covered_is_still_found(deletion):
    """WHOLLY is 10 kb inside a 100 kb deletion. Under reciprocal matching it
    would not be a gene this CNV covers."""
    assert "WHOLLY" in deletion["cnv_gene_symbols"].split(";")


def test_a_deletion_that_removes_an_exon_says_so(deletion):
    assert deletion["cnv_coding_exon_overlap"] is True


def test_a_deletion_sitting_in_an_intron_does_not(source):
    """Inside SPANNING and nowhere near its one coding exon. An intronic deletion
    and one that removes an exon are different findings, and reporting the gene
    without the distinction loses the one that matters."""
    found = source.annotate([cnv(start=1_500_001, end=1_600_000)])[1]

    assert found["cnv_gene_symbols"] == "SPANNING"
    assert found["cnv_coding_exon_overlap"] is False


def test_reaching_that_same_gene_s_exon_does(source):
    found = source.annotate([cnv(start=595_001, end=605_000)])[1]

    assert found["cnv_gene_symbols"] == "SPANNING"
    assert found["cnv_coding_exon_overlap"] is True


def test_the_fixture_exon_is_where_the_boundary_cases_below_assume():
    """BED 1021000-1022000 is 1-based 1,021,001..1,022,000. Without that exact
    interval the four cases below assert nothing."""
    wholly = next(r for r in ROWS["refgene_genes"] if r.split("\t")[3] == "WHOLLY")

    assert json.loads(wholly.split("\t")[6])["cds_exons"].startswith("1021000-1022000")


@pytest.mark.parametrize("start,end,hits", [
    (1_020_001, 1_021_000, False),   # ends on the last base before the exon
    (1_020_001, 1_021_001, True),    # ends on the exon's first base
    (1_022_000, 1_022_500, True),    # starts on the exon's last base
    (1_022_001, 1_022_500, False),   # starts one base past it
])
def test_the_exon_bounds_are_read_as_bed_not_as_positions(source, start, end, hits):
    """The exon list is stored 0-based half-open like the row it sits in, and the
    CNV span is 1-based inclusive. An off-by-one here does not raise -- it reports
    an exon deletion for a variant that stops one base short, which is exactly
    where a reviewer's judgement changes."""
    found = source.annotate([cnv(start=start, end=end)])[1]

    assert found["cnv_coding_exon_overlap"] is hits


# Asserted on a *count*, not on the gene list. Collapsing by symbol also hides a
# duplicated gene row, so a gene-list assertion passes whether or not the
# duplication was removed — the two fixes mask each other. A match count is what
# only dedup protects.
def test_a_record_matching_several_spans_in_one_batch_is_counted_once(source):
    """tabix -R emits a record once per region it matches, and a batch's regions
    routinely sit inside one catalog record. Three deletions in one gene's intron
    returned that gene three times, so it was counted three times, listed three
    times, and reported as three population matches. The regions file is the
    query, not the answer.

    Both spans here sit inside the one ISCA dosage region and nothing else."""
    found = source.annotate([
        cnv(key=1, start=1_200_001, end=1_250_000),
        cnv(key=2, start=1_300_001, end=1_350_000),
    ])

    for key in (1, 2):
        assert found[key]["cnv_clingen_dosage_matches"] == 1
        assert [r["name"] for r in found[key]["cnv_clingen_dosage_regions"]] == ["1p region"]


def test_one_symbol_at_two_separate_loci_is_one_gene(source):
    """Section 3 counts genes, not loci. This CNV covers both UMBRELLA loci, which
    are distinct catalog records rather than one record returned twice — so no
    amount of de-duplicating rows collapses them, and only counting symbols does."""
    found = source.annotate([cnv(start=3_000_001, end=3_700_000)])[1]

    assert found["cnv_gene_count"] == 1
    assert found["cnv_gene_symbols"].split(";").count("UMBRELLA") == 1


def test_the_gene_count_is_the_true_count_even_when_the_list_is_capped(source):
    """Section 3's thresholds are 25 and 35 — right where the detail list is
    capped. A count read from the list would report 25 for every large CNV and
    put a 40-gene deletion in the wrong band."""
    found = source.annotate([cnv(start=2_000_001, end=2_100_000)])[1]

    assert found["cnv_gene_count"] == 30
    assert len(found["cnv_genes"]) == DETAIL_LIMIT


def test_the_flat_symbol_list_survives_where_the_detail_list_does_not(source):
    """It is what a gene panel intersects and what compound het groups on, so
    truncating it to 25 would silently drop a candidate gene. ";"-joined, which is
    what FilterSetEvaluator's `contains` and its panel join both split on."""
    found = source.annotate([cnv(start=2_000_001, end=2_100_000)])[1]

    assert len(found["cnv_gene_symbols"].split(";")) == 30


# --- what is not a copy-number query -----------------------------------------


@pytest.mark.parametrize("variant_class", ["SNV", "MNV", "INS", "INDEL", "INV", "BND"])
def test_only_copy_number_classes_are_asked_about(source, variant_class):
    """An inversion has a span and a breakend has a position, and neither is a
    dosage change. Reporting a population CNV frequency for one would be a claim
    about evidence that does not exist."""
    assert source.annotate([cnv(kind=variant_class)]) == {}


def test_a_call_too_small_for_the_catalogs_is_not_asked_about(source):
    """Below 50 bp, "absent from gnomAD-SV" means "too small to be catalogued",
    not "rare" -- and reporting it as a frequency of nothing would let a rarity
    filter pass every small indel in the genome on evidence never gathered."""
    assert source.annotate([cnv(start=QUERY_START, end=QUERY_START + 30)]) == {}


def test_the_size_floor_is_configurable(catalog_dir):
    coarse = StructuralSource(_Catalogs(catalog_dir), workers=2, min_length=200_000)

    assert coarse.annotate([cnv()]) == {}


def test_a_deletion_whose_span_was_never_modelled_is_not_guessed_at(source):
    """A symbolic <DEL> with no INFO/END has a one-base ref. Deriving the end
    from it would ask the catalogs about a 1 bp deletion and report the answer as
    though it were about the real event."""
    locus = cnv()
    locus["end_pos"] = None

    assert source.annotate([locus]) == {}


def test_a_batch_of_no_cnvs_is_not_an_error(source):
    """A pure-SNV run is the common case. Nothing to ask about is a normal
    outcome, and the caller reads an absent key as "looked up, nothing known"."""
    assert source.annotate([{"key": 9, "chrom": "chr1", "pos": 1_000_001,
                             "ref": "A", "alt": "G", "variant_class": "SNV",
                             "end_pos": 1_000_001}]) == {}


def test_a_locus_from_a_caller_that_models_no_spans_at_all(source):
    """Only the copy-number source reads end_pos and variant_class; a caller that
    sends neither must get an empty answer, not an exception."""
    assert source.annotate([{"key": 9, "chrom": "chr1", "pos": 1_000_001,
                             "ref": "A", "alt": "G"}]) == {}


# --- the sweep ---------------------------------------------------------------


def test_a_long_span_does_not_lend_its_intervals_to_a_later_short_one():
    """The trap in a two-pointer sweep. Admission is driven by each span's end,
    so a long span pulls in intervals starting beyond a later, shorter span --
    and those are still sitting in the active list when it is reached.

    Both sequences must be sorted by start, which is the sweep's contract.
    """
    spans = [
        {"key": "long", "start": 100, "end": 10_000},
        {"key": "short", "start": 200, "end": 300},
    ]
    intervals = [(150, 250, "loss", [], {}), (5_000, 6_000, "loss", [], {})]

    matched = {span["key"]: [i[0] for i in hits] for span, hits in
               _group(_overlapping(spans, intervals))}

    assert matched == {"long": [150, 5_000], "short": [150]}


def test_an_interval_that_ended_before_the_span_began_is_dropped():
    spans = [{"key": "a", "start": 100, "end": 200}, {"key": "b", "start": 900, "end": 1_000}]
    intervals = [(50, 150, "loss", [], {}), (950, 1_100, "loss", [], {})]

    matched = {span["key"]: [i[0] for i in hits] for span, hits in
               _group(_overlapping(spans, intervals))}

    assert matched == {"a": [50], "b": [950]}


def test_every_overlap_is_reported_not_just_the_first():
    """Unlike the single-hit sweep in genomic_context. The rollups need the
    strongest ClinVar classification and the highest population frequency among
    the matches, and neither can be decided from the first one found."""
    spans = [{"key": "a", "start": 100, "end": 1_000}]
    intervals = [(100, 200, "loss", [], {}), (300, 400, "loss", [], {}),
                 (500, 600, "loss", [], {})]

    matched = {span["key"]: [i[0] for i in hits] for span, hits in
               _group(_overlapping(spans, intervals))}

    assert matched == {"a": [100, 300, 500]}


def _group(pairs):
    """(span, interval) pairs to (span, [intervals]), preserving order."""
    out: list = []
    for span, interval in pairs:
        if out and out[-1][0] is span:
            out[-1][1].append(interval)
        else:
            out.append((span, [interval]))
    return out


# --- availability ------------------------------------------------------------


def test_a_missing_catalog_is_skipped_rather_than_failing_the_batch(catalog_dir):
    """A host with DGV but no gnomAD SV should annotate with DGV."""
    partial = StructuralSource(_Catalogs(catalog_dir, present=["dgv_gold"]), workers=1)
    found = partial.annotate([cnv()])[1]

    assert found["cnv_dgv_gold_frequency"] == 0.037
    assert "cnv_gnomad_sv_frequency" not in found


def test_the_declared_fields_are_the_fields_that_can_be_produced(deletion, duplication):
    """The caller records a source's declared fields as unavailable when it did
    not run, which is what makes a filter report NOT EVALUATED instead of a
    count. A field produced but not declared would be written and then reported
    as unanswerable; one declared but never producible is a filter that can never
    resolve."""
    declared = set(StructuralSource.fields)
    produced = set(deletion) | set(duplication)

    assert produced <= declared, f"undeclared: {sorted(produced - declared)}"
    assert declared - produced == set(), f"never produced: {sorted(declared - produced)}"


def test_the_source_declares_that_it_matched_by_overlap():
    """The receipt is a reproducibility contract. "This variant is in gnomAD" and
    "something 50% like it is in gnomAD" are not the same claim."""
    assert StructuralSource.match_method == "reciprocal_overlap"


# --- correspondence with the real catalogs -----------------------------------

REAL_ROOT = Path("/mnt/data/euglid/derived/variant_annotations/v1")


@pytest.mark.skipif(not (REAL_ROOT / "structural").is_dir(), reason="catalogs not on this host")
@pytest.mark.parametrize("catalog", [n for n, s in CATALOGS.items() if s["kinds"]])
def test_the_real_catalogs_still_speak_the_vocabulary_we_map(catalog):
    """The mapping is per-source on purpose, so a rebuild that changed a label
    would silently drop every record carrying it -- no error, just a CNV that
    stops being in DGV. This is the guard against that.

    Unmapped labels are expected and fine: insertions, inversions and breakends
    are deliberately not copy-number changes. What must hold is that the labels
    this module *does* map are still present in the file.
    """
    path = REAL_ROOT / "structural" / f"{catalog}.bed.bgz"
    if not path.exists():
        pytest.skip(f"{catalog} not built on this host")

    seen = set()
    proc = subprocess.run(["gzip", "-dc", str(path)], capture_output=True, text=True, check=True)
    for line in proc.stdout.splitlines():
        cols = line.split("\t")
        if len(cols) >= 5:
            seen.add(cols[4].strip())

    mapped = set(CATALOGS[catalog]["kinds"]) & seen
    assert mapped, (
        f"{catalog} carries {sorted(seen)[:8]} and this module maps "
        f"{sorted(CATALOGS[catalog]['kinds'])} -- nothing would ever match"
    )


@pytest.mark.skipif(not (REAL_ROOT / "structural").is_dir(), reason="catalogs not on this host")
def test_every_default_catalog_is_one_this_module_knows_how_to_read():
    """Catalogs lists the files; this module says what their columns mean. A
    catalog added to one and not the other is either never read or read with no
    vocabulary at all."""
    catalogs = Catalogs(REAL_ROOT, None, None)

    assert set(catalogs.STRUCTURAL_CATALOGS) <= set(CATALOGS)
    assert set(catalogs.STRUCTURAL_OPTIONAL) <= set(CATALOGS)
