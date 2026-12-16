"""benchmarks/phenotype_cases.py and benchmarks/phenotype_benchmark.py: which
ClinVar variants become cases, how a case is planted and how its rank is read.
Exomiser is not run here (tests/test_exomiser.py covers the wrapper)."""
import gzip
import json
import random
import shutil
import subprocess
from pathlib import Path

import pytest

from benchmarks import phenotype_benchmark as bench
from benchmarks import phenotype_cases as cases

needs_bcftools = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")

OBO = """format-version: 1.2

[Term]
id: HP:0000118
name: Phenotypic abnormality

[Term]
id: HP:0001250
name: Seizure
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0011097
name: Epileptic spasms
is_a: HP:0001250 ! Seizure

[Term]
id: HP:0009999
name: Old term
is_obsolete: true
"""

HPOA = "\n".join([
    "#version: 2026-02-16",
    "database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\tsex\tmodifier\taspect\tbiocuration",
    "OMIM:1\tEpilepsy one\t\tHP:0011097\tPMID:1\tPCS\t\t\t\t\tP\tx",
    "OMIM:1\tEpilepsy one\tNOT\tHP:0001250\tPMID:1\tPCS\t\t\t\t\tP\tx",
    "OMIM:1\tEpilepsy one\t\tHP:0002000\tPMID:1\tPCS\t\tHP:0040285\t\t\tP\tx",
    "OMIM:1\tEpilepsy one\t\tHP:0002001\tPMID:1\tPCS\t\t0/4\t\t\tP\tx",
    "OMIM:1\tEpilepsy one\t\tHP:0000006\tPMID:1\tPCS\t\t\t\t\tI\tx",
    "OMIM:2\tTwo modes\t\tHP:0011097\tPMID:1\tPCS\t\t\t\t\tP\tx",
    "OMIM:2\tTwo modes\t\tHP:0000006\tPMID:1\tPCS\t\t\t\t\tI\tx",
    "OMIM:2\tTwo modes\t\tHP:0000007\tPMID:1\tPCS\t\t\t\t\tI\tx",
]) + "\n"


def test_hpoa_keeps_present_phenotypes_and_the_modes_of_inheritance(tmp_path):
    path = tmp_path / "phenotype.hpoa"
    path.write_text(HPOA)

    terms, moi, names = cases.read_hpoa(path)

    # NOT, an excluded frequency and 0/4 are all "the patient does not have it".
    assert terms["OMIM:1"] == ["HP:0011097"]
    assert moi["OMIM:1"] == {"AD"} and moi["OMIM:2"] == {"AD", "AR"}
    assert names["OMIM:1"] == "Epilepsy one"


def test_obo_gives_parents_and_drops_obsolete_terms(tmp_path):
    path = tmp_path / "hp.obo"
    path.write_text(OBO)

    parents = cases.read_obo(path)

    assert parents["HP:0011097"] == ["HP:0001250"]
    assert "HP:0009999" not in parents


def row(**overrides):
    base = {"chrom": "2", "pos": "166000000", "ref": "C", "alt": "T", "id": "100", "clnsig": "Pathogenic",
            "revstat": "criteria_provided,_multiple_submitters,_no_conflicts", "disdb": "MONDO:MONDO:1,OMIM:1",
            "gene": "SCN1A:6323", "mc": "SO:0001583|missense_variant"}
    base.update(overrides)
    return [base[key] for key in ("chrom", "pos", "ref", "alt", "id", "clnsig", "revstat", "disdb", "gene", "mc")]


@pytest.mark.parametrize("overrides, kept", [
    ({}, True),
    ({"clnsig": "Uncertain_significance"}, False),
    ({"revstat": "criteria_provided,_single_submitter"}, False),
    ({"mc": "SO:0001627|intron_variant"}, False),
    ({"ref": "C" * 60}, False),
    ({"gene": "SCN1A:6323|SCN9A:6335"}, False),
    ({"chrom": "MT"}, False),
    ({"disdb": "OMIM:2"}, False),          # two modes of inheritance
    ({"gene": "TTN:7273"}, False),         # HPO does not link TTN to OMIM:1
])
def test_eligible_variants(overrides, kept):
    terms = {"OMIM:1": ["HP:a"] * 5, "OMIM:2": ["HP:b"] * 5}
    moi = {"OMIM:1": {"AD"}, "OMIM:2": {"AD", "AR"}}
    found = list(cases.eligible([row(**overrides)], terms, moi, {("SCN1A", "OMIM:1"), ("SCN1A", "OMIM:2")}))

    assert bool(found) is kept
    if kept:
        assert found[0].chrom == "chr2" and found[0].disease == "OMIM:1"


def test_terms_are_made_imprecise_but_never_too_general():
    parents = {"HP:0011097": ["HP:0001250"], "HP:0001250": ["HP:0000118"], "HP:0002000": ["HP:0000118"]}
    rng = random.Random(1)
    for _ in range(50):
        chosen, out = cases.imprecise_terms(["HP:0011097", "HP:0001250", "HP:0002000"], parents, rng)
        assert set(chosen) == {"HP:0011097", "HP:0001250", "HP:0002000"}
        assert "HP:0000118" not in out
        assert set(out) <= {"HP:0011097", "HP:0001250", "HP:0002000"}


def variant(gene, disease, pos, chrom="chr2"):
    return cases.Variant(chrom, pos, "C", "T", str(pos), gene, disease, "reviewed_by_expert_panel")


def test_build_draws_each_kind_one_gene_at_a_time_and_is_reproducible():
    terms = {f"OMIM:{n}": [f"HP:{n:07d}{i}" for i in range(6)] for n in range(1, 40)}
    moi = {f"OMIM:{n}": {"AD"} for n in range(1, 20)} | {f"OMIM:{n}": {"AR"} for n in range(20, 39)} | {"OMIM:39": {"XLD"}}
    variants = ([variant(f"AD{n}", f"OMIM:{n}", 1000 + n) for n in range(1, 20)]
                + [variant(f"AR{n}", f"OMIM:{n}", 2000 + n) for n in range(20, 39)]
                + [variant(f"AR{n}", f"OMIM:{n}", 3000 + n) for n in range(20, 39)]
                + [variant("XL", "OMIM:39", 50, chrom="chrX")])

    built = cases.build(variants, terms, moi, {}, {}, 20, random.Random(7))
    again = cases.build(variants, terms, moi, {}, {}, 20, random.Random(7))

    assert [c.case_id for c in built] == [c.case_id for c in again]
    kinds = {c.kind for c in built}
    assert kinds == {"de_novo", "homozygous", "compound_het", "x_dominant_de_novo"}
    assert len({c.gene for c in built}) == len(built)
    pair = next(c for c in built if c.kind == "compound_het")
    assert [v["genotypes"] for v in pair.variants] == [["0/1", "0/1", "0/0"], ["0/1", "0/0", "0/1"]]
    assert len({v["pos"] for v in pair.variants}) == 2
    for case in built:
        # The noise term is another disease's, and every case has one.
        assert case.noise_term in case.hpo_terms
        assert case.noise_term not in terms[case.disease]


def test_ranks_reads_the_best_row_exomiser_ranked(tmp_path):
    tsv = tmp_path / "exomiser.variants.tsv"
    header = "#RANK\tGENE_SYMBOL\tMOI\tEXOMISER_GENE_COMBINED_SCORE\tEXOMISER_GENE_PHENO_SCORE\tWHITELIST_VARIANT\tVCF_ID\tFILTER\tEXOMISER_ACMG_CLASSIFICATION\tEXOMISER_ACMG_EVIDENCE"
    tsv.write_text("\n".join([
        header,
        "1\tOTHER\tAD\t0.99\t0.9\t0\tchr1|5|A|G|.\tPASS\tVUS\t",
        "4\tSCN1A\tAR\t0.70\t0.8\t1\tchr2|10|C|T|.\tPASS\tPATHOGENIC\tPS2,PP4_Moderate",
        "2\tSCN1A\tAD\t0.80\t0.8\t1\tchr2|10|C|T|.\tPASS\tPATHOGENIC\tPS2,PP4_Moderate",
        "9\tSCN1A\tANY\t0.0\t0.8\t1\tchr2|10|C|T|.\tfreq\tNOT_AVAILABLE\t",
    ]) + "\n")

    found = bench.ranks(tsv, ["chr2|10|C|T|."])

    assert found == {"rank": 2, "gene": "SCN1A", "moi": "AD", "score": 0.8, "phenotype_score": 0.8,
                     "whitelisted": True, "acmg": "PATHOGENIC", "acmg_evidence": "PS2,PP4_Moderate"}
    assert bench.ranks(tsv, ["chr3|1|A|C|."]) == {"rank": None}


def test_summary_counts_top_k_and_misses_per_arm_and_kind():
    results = [
        {"arm": "default", "kind": "de_novo", "rank": 1, "whitelisted": True, "error": None},
        {"arm": "default", "kind": "de_novo", "rank": 7, "whitelisted": False, "error": None},
        {"arm": "default", "kind": "homozygous", "rank": None, "error": None},
        {"arm": "default", "kind": "homozygous", "rank": None, "error": "ExomiserFailed: x"},
    ]

    summary = bench.summarize(results)["default"]

    assert summary["all"] == {"cases": 3, "top1": 1, "top5": 1, "top10": 2, "missed": 1, "median_rank": 7}
    assert summary["de_novo"]["top1"] == 1 and summary["homozygous"]["missed"] == 1
    assert summary["whitelisted"]["cases"] == 1 and summary["errors"] == 1


BACKGROUND = """##fileformat=VCFv4.2
##contig=<ID=chr2,length=242193529>
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA12878\tNA12891\tNA12892
chr2\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/1\t0/0
chr2\t300\t.\tC\tT,A\t50\tPASS\t.\tGT\t0/1\t0/2\t0/0
"""


@needs_bcftools
def test_a_case_is_planted_into_the_prepared_background(tmp_path):
    plain = tmp_path / "merged.vcf"
    plain.write_text(BACKGROUND)
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    prepared = tmp_path / "background.tagged.vcf.gz"
    bench.prepare(tmp_path / "merged.vcf.gz", prepared)
    case = {"variants": [{"chrom": "chr2", "pos": 200, "ref": "G", "alt": "A",
                          "genotypes": ["0/1", "0/0", "0/1"]}]}
    roles = {"NA12878": "proband", "NA12891": "father", "NA12892": "mother"}

    ids = bench.planted_vcf(case, prepared, bench.samples(prepared), roles, tmp_path / "planted.vcf.gz")
    bench.case_vcf(prepared, tmp_path / "planted.vcf.gz", tmp_path / "case.vcf.gz")

    with gzip.open(tmp_path / "case.vcf.gz", "rt") as handle:
        records = [line.split("\t") for line in handle if not line.startswith("#")]
    assert ids == ["chr2|200|G|A|."]
    assert [r[2] for r in records] == ["chr2|100|A|G|.", "chr2|200|G|A|.", "chr2|300|C|T|.", "chr2|300|C|A|."]
    planted = records[1]
    assert planted[8] == "GT:AD:DP:GQ"
    # Proband het, father reference, mother het: the column order is the background's.
    assert [call.split(":")[0] for call in planted[9:]] == ["0/1", "0/0", "0/1"]
