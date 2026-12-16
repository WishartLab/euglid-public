"""X3's reading of the two engines on one transcript."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmarks.consequence_concordance import (annovar_class, annovar_on, compare, standard_cdna,  # noqa: E402
                                                three_letter, vep_class)


def test_annovar_is_read_on_the_transcript_vep_picked():
    payload = {"transcript_consequences": ["SCN2A:NM_001040142.2:exon14:c.A2602C:p.N868H",
                                           "SCN2A:NM_021007.3:exon15:c.A2647C:p.N883H"]}
    assert annovar_on("NM_021007.4", payload) == ("c.A2647C", "p.N883H")
    assert annovar_on("NM_999999.1", payload) == (None, None)


def test_classes_from_each_engines_vocabulary():
    assert annovar_class("p.N883H", {}) == "missense"
    assert annovar_class("p.R12R", {}) == "synonymous"
    assert annovar_class("p.R12X", {}) == "stop_gained"
    assert annovar_class("p.X120R", {}) == "stop_lost"
    assert annovar_class("p.L473fs", {}) == "frameshift"
    assert annovar_class("p.41_42del", {}) == "inframe_indel"
    assert annovar_class(None, {"typeseq": "splicing", "distance_splice_junction": 1}) == "splice_site"
    assert annovar_class(None, {"typeseq": "intronic"}) == "non_coding"
    assert vep_class("splice_region_variant,synonymous_variant") == "synonymous"
    assert vep_class("splice_donor_variant,intron_variant") == "splice_site"
    assert vep_class("intron_variant") == "non_coding"


def test_hgvs_spellings_are_compared_in_one_form():
    assert standard_cdna("c.G2647A") == "c.2647G>A"
    assert three_letter("p.N883H") == "p.Asn883His"
    assert three_letter("p.R12R") == "p.Arg12="
    assert three_letter("p.R12X") == "p.Arg12Ter"


def test_compare_counts_agreement_on_mane():
    loci = [{"key": 0, "chrom": "chr2", "pos": 1, "ref": "A", "alt": "C"},
            {"key": 1, "chrom": "chr2", "pos": 2, "ref": "A", "alt": "C"}]
    consequence = {0: {"transcript_consequences": ["SCN2A:NM_021007.3:exon15:c.A2647C:p.N883H"]},
                   1: {"typeseq": "intronic"}}
    vep = {0: {"vep_mane_select": "NM_021007.3", "vep_consequence": "missense_variant",
               "vep_hgvsc": "ENST1:c.2647A>C", "vep_hgvsp": "ENSP1:p.Asn883His"},
           1: {"vep_mane_select": "NM_021007.3", "vep_consequence": "splice_region_variant,intron_variant"}}

    _, summary = compare(loci, consequence, vep)

    assert summary["on_mane_select"] == 2 and summary["class_agreement"] == 1.0
    assert summary["hgvs_c_substitutions"] == {"n": 1, "agree": 1}
    assert summary["hgvs_p_substitutions"] == {"n": 1, "agree": 1}
