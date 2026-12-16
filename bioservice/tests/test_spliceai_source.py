"""SpliceAI's precomputed scores (X8), read the way the source reads them, from a
small bgzipped VCF shaped like Illumina's masked hg38 files (bare contig names,
the 10-field INFO, an entry per overlapping gene)."""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.catalogs import Catalogs  # noqa: E402
from variants.sources.spliceai import SpliceAISource, parse_spliceai  # noqa: E402

pytestmark = pytest.mark.skipif(not (shutil.which("bgzip") and shutil.which("tabix") and shutil.which("bcftools")),
                                reason="htslib tools not on PATH")

VCF = """##fileformat=VCFv4.0
##contig=<ID=7,length=159345973>
##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 variant annotation">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
7\t2918597\t.\tG\tA\t.\t.\tSpliceAI=A|CARD11|0.00|0.03|0.00|0.01|-11|10|4|-2
7\t2918597\t.\tG\tC\t.\t.\tSpliceAI=C|CARD11|0.41|0.02|0.00|0.00|3|10|4|-2
7\t2918700\t.\tT\tG\t.\t.\tSpliceAI=G|CARD11|0.05|0.00|0.00|0.00|1|2|3|4,G|OTHER|0.00|0.00|0.62|0.00|1|2|3|4
"""


INDEL_VCF = """##fileformat=VCFv4.0
##contig=<ID=7,length=159345973>
##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 variant annotation">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
7\t2918597\t.\tG\tGT\t.\t.\tSpliceAI=GT|CARD11|0.00|0.00|0.27|0.00|1|2|3|4
7\t2918600\t.\tACGTA\tA\t.\t.\tSpliceAI=A|CARD11|0.00|0.55|0.00|0.00|1|2|3|4
"""


def write_catalog(root: Path, name: str, text: str) -> None:
    plain = root / name
    plain.write_text(text)
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", f"{plain}.gz"], check=True)


def install(tmp_path: Path, indel: bool = False) -> Catalogs:
    root = tmp_path / "v1" / "spliceai"
    root.mkdir(parents=True)
    write_catalog(root, "spliceai_scores.masked.snv.hg38.vcf", VCF)
    if indel:
        write_catalog(root, "spliceai_scores.masked.indel.hg38.vcf", INDEL_VCF)
    return Catalogs(tmp_path / "v1", None, None)


def test_reads_the_score_for_our_allele_from_bare_contig_files(tmp_path):
    source = SpliceAISource(install(tmp_path), workers=1)
    assert source.available()[0]

    found = source.annotate([
        {"key": 1, "chrom": "chr7", "pos": 2918597, "ref": "G", "alt": "A"},
        {"key": 2, "chrom": "chr7", "pos": 2918597, "ref": "G", "alt": "C"},
        {"key": 3, "chrom": "chr7", "pos": 2918700, "ref": "T", "alt": "G"},
        {"key": 4, "chrom": "chr7", "pos": 5, "ref": "A", "alt": "G"},
    ])

    assert found[1]["spliceai_ds_max"] == 0.03
    assert found[2]["spliceai_ds_max"] == 0.41 and found[2]["spliceai_ds_ag"] == 0.41
    # Two genes: the stronger prediction, with its gene.
    assert found[3]["spliceai_ds_max"] == 0.62 and found[3]["spliceai_gene"] == "OTHER"
    assert 4 not in found


def test_each_locus_is_asked_only_of_the_file_that_can_hold_it(tmp_path, monkeypatch):
    # The indel file was being asked for every SNV of a genome, and those lookups
    # were the slowest step of a whole-genome batch.
    source = SpliceAISource(install(tmp_path, indel=True), workers=1)
    asked = []
    query = source._query
    monkeypatch.setattr(source, "_query", lambda path, contig, group: (
        asked.append((Path(path).name.split(".")[2], sorted(l["key"] for l in group))),
        query(path, contig, group))[1])

    found = source.annotate([
        {"key": 1, "chrom": "chr7", "pos": 2918597, "ref": "G", "alt": "C"},
        {"key": 2, "chrom": "chr7", "pos": 2918597, "ref": "G", "alt": "GT"},
        {"key": 3, "chrom": "chr7", "pos": 2918600, "ref": "ACGTA", "alt": "A"},
        {"key": 4, "chrom": "chr7", "pos": 2918610, "ref": "AC", "alt": "GT"},
    ])

    assert sorted(asked) == [("indel", [2, 3]), ("snv", [1])]
    assert found[1]["spliceai_ds_max"] == 0.41
    assert found[2]["spliceai_ds_max"] == 0.27 and found[2]["spliceai_ds_dg"] == 0.27
    assert found[3]["spliceai_ds_max"] == 0.55
    # A two-base substitution is in neither file.
    assert 4 not in found


def test_not_installed_is_unavailable_with_the_remedy(tmp_path):
    usable, detail = SpliceAISource(Catalogs(tmp_path, None, None)).available()

    assert not usable
    assert "BaseSpace" in detail


def test_release_names_the_files(tmp_path):
    assert install(tmp_path).release("spliceai").startswith(
        "SpliceAI precomputed, masked, hg38 (spliceai_scores.masked.snv.hg38.vcf.gz dated")


def test_parse_ignores_other_alleles_and_malformed_entries():
    assert parse_spliceai("A|G1|0.1|0.2|0.3|0.4|1|2|3|4", "C") is None
    assert parse_spliceai("A|G1|x|0.2|0.3|0.4|1|2|3|4", "A") is None
    assert parse_spliceai("A|G1|0.1|0.2|0.3|0.4|1|2|3|4", "A")["spliceai_ds_max"] == 0.4


def test_a_few_hundred_loci_are_still_spread_over_the_workers(tmp_path):
    # The rare loci of a batch are a few thousand at most; at a 2,000-locus
    # minimum they ran as one or two queries while the other workers idled.
    source = SpliceAISource(install(tmp_path), workers=4)
    group = [{"key": i, "chrom": "chr7", "pos": i, "ref": "A", "alt": "G"} for i in range(1, 1_001)]

    chunks = source._split("snv.vcf.gz", "7", group)

    assert [len(c[2]) for c in chunks] == [250, 250, 250, 250]
    assert len(source._split("snv.vcf.gz", "7", group[:200])) == 1
