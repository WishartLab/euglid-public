"""Tests for the researcher-table artifact (build_table) and VCF export
(query_export_vcf). ClinVar lookups (which call back to Rails over HTTP) are
monkeypatched so the tests stay offline."""
from __future__ import annotations

import json

import pysam
import pytest

from services.VCFileParser import VCFileProcessor as VP


VCF_TEXT = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=248956422>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
    "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\n"
    "chr1\t200\t.\tC\tT\t60\tPASS\t.\tGT:DP:GQ\t1/1:40:80\n"
    "chr1\t300\t.\tG\tA\t70\tPASS\t.\tGT:DP:GQ\t0/1:20:50\n"
)


@pytest.fixture
def processed_vcf(tmp_path):
    """Write a small bgzipped + tabixed normalized VCF and a manifest, and
    return a VCFileProcessor pointed at that stem."""
    stem = tmp_path / "variants"
    plain = tmp_path / "variants.normalized.vcf"
    plain.write_text(VCF_TEXT)
    gz = f"{stem}.normalized.vcf.gz"
    pysam.tabix_compress(str(plain), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)

    proc = VP(f"{stem}.vcf")
    manifest = {
        "contig_abs_start": {"chr1": 1},
        "genome_abs_length": 248956422,
        "total_variant_count": 3,
    }
    with open(proc.manifest_path, "w") as f:
        json.dump(manifest, f)
    return proc


def _patch_clinvar(monkeypatch, matched, annotations):
    from services import ClinVarService as cvs_mod
    monkeypatch.setattr(
        cvs_mod.ClinVarService, "get_clinvar_matches_for_chrom",
        staticmethod(lambda chrom, keys: matched),
    )
    monkeypatch.setattr(
        cvs_mod.ClinVarService, "batch_exact_lookup",
        staticmethod(lambda keys: annotations),
    )


def test_build_table_matched_only_with_significance_and_genotype(processed_vcf, monkeypatch):
    # chr1:100 A>G pathogenic (significant); chr1:200 C>T benign (matched, not
    # significant); chr1:300 G>A is NOT a ClinVar match → excluded from the table.
    matched = {(100, "A", "G"), (200, "C", "T")}
    annotations = {
        ("chr1", 100, "A", "G"): {"clinical_significance": "Pathogenic", "gene_info": "BRCA1:672", "review_stars": 2},
        ("chr1", 200, "C", "T"): {"clinical_significance": "Benign", "gene_info": "GENE2:2"},
    }
    _patch_clinvar(monkeypatch, matched, annotations)

    path = processed_vcf.build_table()
    data = json.loads(open(path).read())

    assert data["match_count"] == 2
    assert data["significant_count"] == 1
    assert data["not_in_db_count"] == 1  # 3 total − 2 matched

    rows = {r["pos"]: r for r in data["rows"]}
    assert set(rows.keys()) == {100, 200}  # 300 excluded (not a ClinVar match)
    assert rows[100]["significant"] is True
    assert rows[200]["significant"] is False
    assert rows[100]["abs_pos"] == 100
    assert rows[100]["clinvar"]["gene_info"] == "BRCA1:672"

    g = rows[100]["genotype"]
    assert g["zygosity"] == "heterozygous"
    assert g["read_depth"] == 30
    assert g["genotype_quality"] == 99


def test_query_export_vcf_returns_header_and_selected_records(processed_vcf):
    vcf = processed_vcf.query_export_vcf([100, 300])
    assert "##fileformat=VCFv4.2" in vcf       # original header preserved
    assert "#CHROM\tPOS" in vcf
    assert "\t100\t" in vcf                     # requested
    assert "\t300\t" in vcf                     # requested
    assert "\t200\t" not in vcf                 # not requested → excluded
