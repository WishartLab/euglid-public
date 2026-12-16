"""tools/denovo_gate.py and POST /variants/denovo-gate. The trio below is
written to test each of slivar's de novo checks once; the end-to-end tests run
the real slivar (SLIVAR_BIN, or the `slivar` conda env) and skip without it."""
import gzip
import shutil
import subprocess
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from tools import denovo_gate

SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}
TRIO = [{"name": "KID", "role": "proband", "sex": "male"},
        {"name": "MOM", "role": "mother", "sex": "female"},
        {"name": "DAD", "role": "father", "sex": "male"}]
HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=10000>
##contig=<ID=chrX,length=10000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth in a reference block">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tKID\tMOM\tDAD
"""
FMT = "GT:AD:DP:GQ:MIN_DP"
# (chrom, pos, ref, alt, kid, mom, dad); each person is GT:AD:DP:GQ:MIN_DP.
RECORDS = [
    # Passes denovo(): a clean het, both parents 0/0 with no alt reads.
    ("chr1", 100, "A", "G", "0/1:10,10:20:99:.", "0/0:20,0:20:60:.", "0/0:18,0:18:60:."),
    # A parent with an alt read at allele balance 0.05: hom-ref needs below 0.02.
    ("chr1", 200, "C", "T", "0/1:10,10:20:99:.", "0/0:19,1:20:60:.", "0/0:18,0:18:60:."),
    # The child's allele balance is 0.1, below 0.2.
    ("chr1", 300, "G", "A", "0/1:18,2:20:99:.", "0/0:20,0:20:60:.", "0/0:18,0:18:60:."),
    # Both parents from reference blocks (no AD): read as GATK does, passes.
    ("chr1", 400, "T", "C", "0/1:10,10:20:99:.", "0/0:.:25:60:22", "0/0:.:30:60:28"),
    # A reference block of 4 reads in the mother: fewer than 6.
    ("chr1", 500, "A", "T", "0/1:10,10:20:99:.", "0/0:.:5:60:4", "0/0:18,0:18:60:."),
    # Inherited: not a candidate at all.
    ("chr1", 600, "C", "A", "0/1:10,10:20:99:.", "0/1:10,10:20:99:.", "0/0:18,0:18:60:."),
    # A son's X: x_denovo() passes, denovo() does not (he is not heterozygous).
    ("chrX", 1000, "C", "G", "1/1:0,15:15:40:.", "0/0:20,0:20:60:.", "0/0:12,0:12:30:."),
]

needs_bcftools = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")
needs_slivar = pytest.mark.skipif(denovo_gate.slivar_binary() is None or shutil.which("bcftools") is None,
                                  reason="slivar (SLIVAR_BIN or the slivar env) or bcftools not available")


def write_trio(path: Path, records=RECORDS) -> Path:
    body = "".join("\t".join([c, str(p), ".", r, a, "50", "PASS", ".", FMT, k, m, d]) + "\n"
                   for c, p, r, a, k, m, d in records)
    plain = path.with_suffix("")
    plain.write_text(HEADER + body)
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-f", "-t", str(path)], check=True)
    return path


def rows(path: Path) -> list[list[str]]:
    return [line.rstrip("\n").split("\t") for line in path.read_text().splitlines() if not line.startswith("#")]


def test_the_functions_file_is_slivar_v031():
    assert denovo_gate._sha256(denovo_gate.FUNCTIONS) == denovo_gate.FUNCTIONS_SHA256
    assert denovo_gate.functions_config() == {"min_GQ": 20, "min_AB": 0.2, "min_DP": 6,
                                              "min_male_X_GQ": 10, "min_male_X_DP": 6}


def test_reference_blocks_are_read_as_gatk_reads_them(tmp_path):
    source = tmp_path / "candidates.vcf.gz"
    with gzip.open(source, "wt") as handle:
        handle.write(HEADER)
        handle.write("chr1\t400\t.\tT\tC\t50\tPASS\t.\tGT:DP:GQ:MIN_DP\t0/1:20:99:.\t0/0:25:60:22\t0|0:30:60:.\n")
        handle.write("chr1\t500\t.\tA\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:10,10:20:99\t0/0:19,1:20:60\t0/1:9,9:18:60\n")
    out = tmp_path / "read.vcf"

    assert denovo_gate.reference_block_ad(source, out) == 2
    block, called = rows(out)
    # AD (MIN_DP, 0) and DP MIN_DP; the father's block has no MIN_DP, so DP.
    assert block[8] == "GT:DP:GQ:MIN_DP:AD"
    assert block[9:] == ["0/1:20:99:.:.", "0/0:22:60:22:22,0", "0|0:30:60:.:30,0"]
    # Allele depths already there, and a parent who is not 0/0, are untouched.
    assert called[8:] == ["GT:AD:DP:GQ", "0/1:10,10:20:99", "0/0:19,1:20:60", "0/1:9,9:18:60"]


def test_a_host_without_slivar_or_a_run_without_both_parents_is_a_skip(tmp_path, monkeypatch):
    monkeypatch.setenv("SLIVAR_BIN", str(tmp_path / "missing"))
    assert denovo_gate.run(tmp_path / "x.vcf.gz", tmp_path, TRIO) == {"skipped": "slivar is not installed on this host"}

    fake = tmp_path / "slivar"
    fake.write_text("#!/bin/sh\n")
    fake.chmod(0o755)
    monkeypatch.setenv("SLIVAR_BIN", str(fake))
    assert "both parents" in denovo_gate.run(tmp_path / "x.vcf.gz", tmp_path, TRIO[:2])["skipped"]


def test_a_functions_file_that_is_not_the_pinned_one_is_refused(tmp_path, monkeypatch):
    fake = tmp_path / "slivar"
    fake.write_text("#!/bin/sh\n")
    fake.chmod(0o755)
    monkeypatch.setenv("SLIVAR_BIN", str(fake))
    edited = tmp_path / "slivar-functions.js"
    edited.write_text(denovo_gate.FUNCTIONS.read_text().replace("min_GQ: 20", "min_GQ: 10"))
    monkeypatch.setattr(denovo_gate, "FUNCTIONS", edited)

    with pytest.raises(denovo_gate.DenovoGateFailed, match="sha256"):
        denovo_gate.run(tmp_path / "x.vcf.gz", tmp_path / "work", TRIO)


@needs_slivar
def test_each_check_against_the_real_slivar(tmp_path):
    vcf = write_trio(tmp_path / "trio.vcf.gz")

    result = denovo_gate.run(vcf, tmp_path / "work", TRIO)

    assert result["candidates"] == 6            # every record but the inherited one
    assert result["passed"] == 3
    assert result["reference_block_calls"] == 3
    assert result["version"] == "0.3.1"
    assert result["functions"]["sha256"] == denovo_gate.FUNCTIONS_SHA256
    passing = {(row[0], int(row[1])): row[4:] for row in rows(Path(result["passing_path"]))}
    assert passing == {("chr1", 100): ["KID", "."], ("chr1", 400): ["KID", "."], ("chrX", 1000): [".", "KID"]}


@needs_slivar
def test_sample_columns_are_read_by_role_not_by_order(tmp_path):
    """The parents first in the file: the subset puts the child first again."""
    reordered = HEADER.replace("KID\tMOM\tDAD", "DAD\tMOM\tKID")
    records = [(c, p, r, a, d, m, k) for c, p, r, a, k, m, d in RECORDS]
    plain = tmp_path / "trio.vcf"
    plain.write_text(reordered + "".join("\t".join([c, str(p), ".", r, a, "50", "PASS", ".", FMT, x, y, z]) + "\n"
                                         for c, p, r, a, x, y, z in records))
    vcf = tmp_path / "trio.vcf.gz"
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(vcf), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-f", "-t", str(vcf)], check=True)

    assert denovo_gate.run(vcf, tmp_path / "work", TRIO)["passed"] == 3


@needs_bcftools
def test_endpoint(tmp_path, monkeypatch):
    from main import app

    client = TestClient(app)
    vcf = write_trio(tmp_path / "trio.vcf.gz")
    body = {"vcf_path": str(vcf), "work_dir": str(tmp_path / "work"), "samples": TRIO}

    missing = client.post("/variants/denovo-gate", json={**body, "vcf_path": str(tmp_path / "none.vcf.gz")},
                          headers=SECRET).json()
    assert missing["success"] is False and "no such VCF" in missing["error"]

    monkeypatch.setenv("SLIVAR_BIN", str(tmp_path / "missing"))
    skipped = client.post("/variants/denovo-gate", json=body, headers=SECRET).json()
    assert skipped["success"] is True and skipped["skipped"] == "slivar is not installed on this host"

    def failing(*_):
        raise denovo_gate.DenovoGateFailed("slivar expr failed: boom")
    monkeypatch.setattr(denovo_gate, "run", failing)
    assert client.post("/variants/denovo-gate", json=body, headers=SECRET).status_code == 500


@needs_slivar
def test_endpoint_with_the_real_slivar(tmp_path):
    from main import app

    vcf = write_trio(tmp_path / "trio.vcf.gz")
    answer = TestClient(app).post("/variants/denovo-gate", headers=SECRET, json={
        "vcf_path": str(vcf), "work_dir": str(tmp_path / "work"), "samples": TRIO}).json()

    assert answer["success"] is True
    assert answer["passed"] == 3 and answer["reference_block_calls"] == 3
    assert Path(answer["passing_path"]).is_file()
