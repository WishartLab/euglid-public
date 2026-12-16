"""tools/homozygosity.py and POST /variants/homozygosity. bcftools roh runs for
real on a small file; upd is a stand-in that writes one of the real tool's
region lines, from the CEPH trio run that calibrated the thresholds."""
import shutil
import stat
import subprocess
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from tools import homozygosity

pytestmark = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")
SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}

# A real line of upd 0.1.1's `regions` output (planted chr15 maternal isodisomy).
UPD_LINE = ("chr15\t17010141\t101916528\tORIGIN=MATERNAL;TYPE=ISODISOMY/DELETION;LOW_SIZE=84906386;"
            "INF_SITES=26613;SNPS=90210;HET_HOM=0/26613;OPP_SITES=3;START_LOW=17000000;END_HIGH=101920000;HIGH_SIZE=84920000")


def markers_vcf(tmp_path: Path) -> Path:
    """chr1 with 2 Mb of homozygous common SNPs between heterozygous ones, and
    GNOMAD_AF on every record, as markers() writes it."""
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422>", "##contig=<ID=chrX,length=156040895>",
             '##INFO=<ID=GNOMAD_AF,Number=A,Type=Float,Description="gnomAD AF">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tmum\tdad"]
    for i in range(1500):
        pos = 100_000 + i * 2_500
        gt = "1/1" if 1_000_000 <= pos <= 3_000_000 else ("0/1" if i % 2 else "0/0")
        lines.append(f"chr1\t{pos}\t.\tA\tG\t50\tPASS\tGNOMAD_AF=0.4\tGT\t{gt}\t0/1\t0/1")
    plain = tmp_path / "markers.vcf"
    plain.write_text("\n".join(lines) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", "-f", f"{plain}.gz"], check=True)
    return tmp_path / "markers.vcf.gz"


def test_roh_keeps_the_long_run_and_summarises_it(tmp_path):
    result = homozygosity.roh(markers_vcf(tmp_path), "kid", tmp_path, with_af=True)

    [region] = result["regions"]
    assert region["chrom"] == "chr1" and region["length"] >= homozygosity.MIN_ROH
    assert 900_000 <= region["start"] <= 1_100_000 and 2_900_000 <= region["end"] <= 3_100_000
    assert result["summary"]["regions"] == 1 and result["summary"]["autosomal_mb"] >= 1.0
    assert result["frequencies"] == "gnomAD genomes (GNOMAD_AF)"
    assert "-t ^chrX" in result["command"]


def test_upd_lines_are_read_with_their_origin_type_and_sites():
    region = homozygosity.parse_upd_line(UPD_LINE)

    assert region == {"chrom": "chr15", "start": 17010141, "end": 101916528, "origin": "maternal",
                      "type": "isodisomy/deletion", "informative_sites": 26613, "snps": 90210, "opposing_sites": 3}
    assert homozygosity.parse_upd_line("chr1\t5") is None


def test_upd_runs_at_the_calibrated_thresholds(tmp_path, monkeypatch):
    fake = tmp_path / "upd"
    fake.write_text("#!/bin/bash\necho \"$@\" > \"$(dirname \"$0\")/upd.args\"\n"
                    "for i in $(seq 1 $#); do [ \"${!i}\" = \"--out\" ] && j=$((i+1)) && "
                    f"printf '%s\\n' '{UPD_LINE}' > \"${{!j}}\"; done\nexit 0\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("UPD_BIN", str(fake))

    result = homozygosity.upd(markers_vcf(tmp_path), "kid", "mum", "dad", tmp_path)

    args = (tmp_path / "upd.args").read_text().split()
    assert args[args.index("--min-sites") + 1] == "50" and args[args.index("--min-size") + 1] == "1000000"
    assert args[args.index("--af-tag") + 1] == "GNOMAD_AF"
    assert result["regions"][0]["origin"] == "maternal" and result["summary"]["regions"] == 1


def test_upd_says_when_it_is_not_installed(tmp_path, monkeypatch):
    monkeypatch.setenv("UPD_BIN", str(tmp_path / "nowhere"))

    assert "not installed" in homozygosity.upd(tmp_path / "x.vcf.gz", "kid", "mum", "dad", tmp_path)["skipped"]


def test_without_both_parents_upd_is_skipped_with_the_reason(tmp_path, monkeypatch):
    source = markers_vcf(tmp_path)
    monkeypatch.setattr(homozygosity, "gnomad_file", lambda contig: None)

    result = homozygosity.run(source, tmp_path / "work", "kid", "mum", None)

    assert result["upd"] == {"skipped": "UPD needs both parents in the run"}
    # Without gnomAD frequencies roh uses its documented default.
    assert result["roh"]["frequencies"] == "default 0.4"


class TestEndpoint:
    @pytest.fixture
    def client(self):
        import main
        return TestClient(main.app)

    def test_a_missing_or_unindexed_file_is_an_answer(self, client, tmp_path):
        missing = client.post("/variants/homozygosity", headers=SECRET,
                              json={"vcf_path": str(tmp_path / "gone.vcf.gz"), "work_dir": str(tmp_path), "proband": "kid"}).json()
        assert missing == {"success": False, "roh": None, "upd": None, "seconds": None, "error": f"no such VCF: {tmp_path / 'gone.vcf.gz'}"}

        bare = tmp_path / "bare.vcf.gz"
        bare.write_bytes(b"")
        unindexed = client.post("/variants/homozygosity", headers=SECRET,
                                json={"vcf_path": str(bare), "work_dir": str(tmp_path), "proband": "kid"}).json()
        assert unindexed["success"] is False and "no index" in unindexed["error"]

    def test_it_runs_and_returns_the_regions(self, client, tmp_path, monkeypatch):
        source = markers_vcf(tmp_path)
        monkeypatch.setattr(homozygosity, "gnomad_file", lambda contig: None)

        answer = client.post("/variants/homozygosity", headers=SECRET,
                             json={"vcf_path": str(source), "work_dir": str(tmp_path / "w"), "proband": "kid"}).json()

        assert answer["success"] is True
        assert answer["roh"]["summary"]["regions"] >= 0 and answer["upd"]["skipped"]
