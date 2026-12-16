"""tools/exomiser.py and POST /variants/exomiser.

Exomiser itself (Java 21 and 58 GB of data) is not run here. A stand-in `java`
records the command it was given, keeps a copy of the VCF it was handed, and
writes the two tables, so these check what EUGLID hands Exomiser and what it
does when Exomiser is absent or fails. The VCF is prepared with the real bcftools.
"""
import gzip
import json
import shutil
import stat
import subprocess
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from tools import exomiser

pytestmark = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")

SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}

PRESET = """---
analysisMode: PASS_ONLY
inheritanceModes: { AUTOSOMAL_DOMINANT: 0.1 }
steps: [ failedVariantFilter: { }, hiPhivePrioritiser: { } ]
"""

# Writes the tables into the directory the output options name, or fails when
# FAKE_EXOMISER_FAIL is set, as a JVM that could not open its data would.
FAKE_JAVA = """#!/bin/bash
echo "$@" > "$PWD/command.txt"
args=("$@"); for i in "${!args[@]}"; do [ "${args[$i]}" = "--vcf" ] && cp "${args[$((i+1))]}" "$PWD/handed.vcf.gz"; done
if [ -n "$FAKE_EXOMISER_FAIL" ]; then echo "Caused by: cannot open the variant store"; exit 1; fi
printf '#RANK\\tID\\n1\\t1-100-A-G_AD\\n' > "$PWD/exomiser.variants.tsv"
printf '#RANK\\tID\\n1\\tGENE_AD\\n' > "$PWD/exomiser.genes.tsv"
echo "<html></html>" > "$PWD/exomiser.html"
"""


@pytest.fixture
def install(tmp_path, monkeypatch) -> Path:
    """An Exomiser directory as DEPLOYMENT.md lays it out, with the stand-in java."""
    root = tmp_path / "catalogs" / "exomiser"
    for version in ("14.1.0", "15.1.0"):
        program = root / f"exomiser-cli-{version}"
        (program / "examples").mkdir(parents=True)
        (program / f"exomiser-cli-{version}.jar").write_text("")
        (program / "examples" / "preset-exome-analysis.yml").write_text(PRESET)
    for name in ("2512_hg38", "2602_hg38", "2602_phenotype"):
        (root / name).mkdir()
    java = tmp_path / "java"
    java.write_text(FAKE_JAVA)
    java.chmod(java.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("EXOMISER_JAVA", str(java))
    monkeypatch.setenv("EXOMISER_ROOT", str(root))
    monkeypatch.delenv("EXOMISER_HG38_DATA_VERSION", raising=False)
    monkeypatch.delenv("EXOMISER_PHENOTYPE_DATA_VERSION", raising=False)
    monkeypatch.delenv("FAKE_EXOMISER_FAIL", raising=False)
    return root


# A merged trio's records: a two-ALT site, a plain SNV, and two deletions at one
# position that differ only by END. No END definition in the header, as some
# callers write it.
TRIO_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr20,length=64444167>
##ALT=<ID=DEL,Description="Deletion">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tdad\tmum
chr20\t1000\trs1\tC\tT,G\t50\tPASS\t.\tGT\t0/1\t0/2\t0/0
chr20\t2000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/0
chr20\t5000\t.\tN\t<DEL>\t50\tPASS\tEND=9000\tGT\t0/1\t0/0\t0/0
chr20\t5000\t.\tN\t<DEL>\t50\tPASS\tEND=13000\tGT\t0/0\t0/1\t0/0
"""


@pytest.fixture
def vcf(tmp_path) -> Path:
    plain = tmp_path / "merged.vcf"
    plain.write_text(TRIO_VCF)
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    return tmp_path / "merged.vcf.gz"


def handed_records(work: Path) -> list[list[str]]:
    with gzip.open(work / "handed.vcf.gz", "rt") as handle:
        return [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]


TRIO = [
    {"name": "kid", "family": "F1", "father": "dad", "mother": "mum", "sex": "male", "affected": True},
    {"name": "dad", "family": "F1", "sex": "male", "affected": False},
    {"name": "mum", "family": "F1", "sex": "female", "affected": None},
]


def test_resolve_takes_the_newest_program_and_data(install):
    tool = exomiser.resolve()

    assert tool.version == "15.1.0"
    assert (tool.hg38_version, tool.phenotype_version) == ("2602", "2602")
    assert tool.receipt()["analysis"] == "preset-exome-analysis.yml"


def test_resolve_names_everything_missing(install, monkeypatch):
    (install / "2602_phenotype").rmdir()
    monkeypatch.setenv("EXOMISER_JAVA", str(install / "no-java"))

    with pytest.raises(exomiser.ExomiserUnavailable) as error:
        exomiser.resolve()
    assert "Java 21" in str(error.value) and "phenotype data" in str(error.value)
    assert "GRCh38 data" not in str(error.value)


def test_a_named_data_release_must_be_present(install, monkeypatch):
    monkeypatch.setenv("EXOMISER_HG38_DATA_VERSION", "2512")
    assert exomiser.resolve().hg38_version == "2512"

    monkeypatch.setenv("EXOMISER_HG38_DATA_VERSION", "2406")
    with pytest.raises(exomiser.ExomiserUnavailable):
        exomiser.resolve()


def test_each_record_goes_in_split_with_its_identity_as_its_id(install, vcf, tmp_path):
    work = tmp_path / "work"

    exomiser.run(exomiser.resolve(), vcf=vcf, work_dir=work, proband="kid", sex="male",
                 pedigree=TRIO, hpo_terms=["HP:0001250"])

    records = handed_records(work)
    assert [row[2] for row in records] == [
        "chr20|1000|C|T|.", "chr20|1000|C|G|.", "chr20|2000|A|G|.",
        "chr20|5000|N|<DEL>|9000", "chr20|5000|N|<DEL>|13000",
    ]
    # The genotypes follow the split: the father carried the second ALT.
    assert records[1][9:] == ["0/0", "0/1", "0/0"]
    # The working copy is removed once Exomiser has read it.
    assert not (work / "input.vcf.gz").exists()


def test_the_analysis_is_the_preset_unchanged(install, vcf, tmp_path):
    exomiser.run(exomiser.resolve(), vcf=vcf, work_dir=tmp_path / "work", proband="kid", sex=None,
                 pedigree=TRIO, hpo_terms=["HP:0001250"])

    assert (tmp_path / "work" / "analysis.yml").read_text() == PRESET


def test_an_unreadable_vcf_is_refused(install, tmp_path):
    broken = tmp_path / "broken.vcf"
    broken.write_text("not a vcf\n")

    with pytest.raises(ValueError, match="bcftools could not read"):
        exomiser.run(exomiser.resolve(), vcf=broken, work_dir=tmp_path / "work", proband="kid",
                     sex=None, pedigree=TRIO, hpo_terms=["HP:0001250"])


def test_ped_rows_leave_the_unstated_unstated():
    assert exomiser.ped_lines(TRIO) == [
        "F1\tkid\tdad\tmum\t1\t2",
        "F1\tdad\t0\t0\t1\t1",
        "F1\tmum\t0\t0\t2\t0",   # nobody said whether she is affected
    ]
    assert exomiser.ped_lines([{"name": "solo"}]) == ["FAM1\tsolo\t0\t0\t0\t0"]


def test_run_hands_exomiser_the_family_and_the_phenotype(install, vcf, tmp_path):
    work = tmp_path / "work"

    result = exomiser.run(exomiser.resolve(), vcf=vcf, work_dir=work, proband="kid", sex="male",
                          pedigree=TRIO, hpo_terms=["HP:0001250", "HP:0001263"])

    command = (work / "command.txt").read_text().split()
    assert command[command.index("--vcf") + 1] == str(work / "input.vcf.gz")
    assert command[command.index("--assembly") + 1] == "GRCh38"
    assert command[command.index("--ped") + 1] == str(work / "family.ped")
    assert f"-Dspring.config.location={work / 'application.properties'}" in command
    packet = json.loads((work / "phenopacket.json").read_text())
    assert packet["subject"] == {"id": "kid", "sex": "MALE"}
    assert [feature["type"]["id"] for feature in packet["phenotypicFeatures"]] == ["HP:0001250", "HP:0001263"]
    assert "exomiser.hg38.data-version=2602" in (work / "application.properties").read_text()
    options = (work / "output-options.yml").read_text()
    assert "outputContributingVariantsOnly: false" in options and "TSV_VARIANT, TSV_GENE, HTML" in options
    assert result["variants_path"] == str(work / "exomiser.variants.tsv")
    assert result["report_path"] == str(work / "exomiser.html")
    assert result["receipt"]["version"] == "15.1.0" and result["receipt"]["family_size"] == 3


def test_one_person_needs_no_pedigree(install, vcf, tmp_path):
    exomiser.run(exomiser.resolve(), vcf=vcf, work_dir=tmp_path / "work", proband="solo", sex=None,
                 pedigree=[], hpo_terms=["HP:0001250"])

    assert "--ped" not in (tmp_path / "work" / "command.txt").read_text()
    packet = json.loads((tmp_path / "work" / "phenopacket.json").read_text())
    assert packet["subject"]["sex"] == "UNKNOWN_SEX"


@pytest.mark.parametrize("proband, pedigree, terms, message", [
    ("kid", TRIO, [], "no HPO terms"),
    ("kid", TRIO, ["seizures"], "not HPO term ids"),
    ("cousin", TRIO, ["HP:0001250"], "not in the pedigree"),
    ("a kid", [], ["HP:0001250"], "PED file cannot hold"),
])
def test_what_exomiser_cannot_be_given_is_refused_before_it_starts(install, tmp_path, proband, pedigree, terms, message):
    with pytest.raises(ValueError, match=message):
        exomiser.run(exomiser.resolve(), vcf=tmp_path / "x.vcf", work_dir=tmp_path / "work",
                     proband=proband, sex=None, pedigree=pedigree, hpo_terms=terms)
    assert not (tmp_path / "work").exists()


def test_a_failed_run_quotes_exomisers_log(install, vcf, tmp_path, monkeypatch):
    monkeypatch.setenv("FAKE_EXOMISER_FAIL", "1")

    with pytest.raises(exomiser.ExomiserFailed, match="cannot open the variant store"):
        exomiser.run(exomiser.resolve(), vcf=vcf, work_dir=tmp_path / "work",
                     proband="kid", sex=None, pedigree=TRIO, hpo_terms=["HP:0001250"])


class TestEndpoint:
    @pytest.fixture
    def client(self):
        import main
        return TestClient(main.app)

    @pytest.fixture(autouse=True)
    def _vcf(self, vcf):
        self.vcf = vcf

    def body(self, tmp_path, **changes):
        return {"vcf_path": str(self.vcf), "work_dir": str(tmp_path / "work"), "proband": "kid",
                "pedigree": TRIO, "hpo_terms": ["HP:0001250"], **changes}

    def test_it_runs_and_names_the_tables(self, client, install, tmp_path):
        answer = client.post("/variants/exomiser", json=self.body(tmp_path), headers=SECRET).json()

        assert answer["success"] is True and answer["unavailable"] is False
        assert Path(answer["variants_path"]).is_file() and Path(answer["genes_path"]).is_file()
        assert answer["receipt"]["hg38_data"] == "2602"

    def test_a_host_without_exomiser_says_so(self, client, install, tmp_path, monkeypatch):
        monkeypatch.setenv("EXOMISER_ROOT", str(tmp_path / "nowhere"))

        answer = client.post("/variants/exomiser", json=self.body(tmp_path), headers=SECRET).json()

        assert answer["success"] is False and answer["unavailable"] is True
        assert "DEPLOYMENT.md" in answer["error"]

    def test_a_missing_file_or_bad_family_is_an_answer_not_an_error(self, client, install, tmp_path):
        missing = client.post("/variants/exomiser", headers=SECRET,
                              json=self.body(tmp_path, vcf_path=str(tmp_path / "gone.vcf"))).json()
        assert missing["success"] is False and "no such VCF" in missing["error"]

        stranger = client.post("/variants/exomiser", headers=SECRET,
                               json=self.body(tmp_path, proband="cousin")).json()
        assert stranger["success"] is False and stranger["unavailable"] is False

    def test_exomiser_not_finishing_is_a_500(self, client, install, tmp_path, monkeypatch):
        monkeypatch.setenv("FAKE_EXOMISER_FAIL", "1")

        response = client.post("/variants/exomiser", json=self.body(tmp_path), headers=SECRET)

        assert response.status_code == 500
        assert "cannot open the variant store" in response.json()["detail"]

    def test_it_needs_the_secret(self, client, install, tmp_path):
        assert client.post("/variants/exomiser", json=self.body(tmp_path)).status_code in (401, 403)
