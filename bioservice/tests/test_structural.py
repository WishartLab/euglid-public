"""tools/structural.py and POST /variants/structural. bcftools runs for real;
stranger is a stand-in that writes the real tool's output (stranger 0.10.2 on
DRAGEN's NA12878 repeats), and AnnotSV's table is four records of its real run
over DRAGEN's NA12878 SVs (AnnotSV 3.5.9, annotations 3.5, 2026-11-17)."""
import json
import shutil
import stat
import subprocess
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from tools import structural

pytestmark = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")
SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}

HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr3,length=198295559>
##contig=<ID=chr4,length=190214555>
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=INS,Description="Insertion">
##ALT=<ID=STR12,Description="12 repeats">
##ALT=<ID=STR45,Description="45 repeats">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type">
##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat id">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Repeat counts">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tkid\tmum
"""
RECORDS = [
    "chr3\t1000\t.\tC\tT\t50\tPASS\t.\tGT:REPCN\t0/1:.\t0/0:.",
    "chr3\t63912684\t.\tG\t<STR12>\t.\tPASS\tEND=63912714;REPID=ATXN7\tGT:REPCN\t0/1:10/12\t0/0:10/10",
    "chr3\t90000000\t.\tN\t<DEL>\t.\tPASS\tEND=90005000;SVTYPE=DEL\tGT:REPCN\t0/1:.\t0/0:.",
    "chr4\t3074876\t.\tC\t<STR45>\t.\tPASS\tEND=3074933;REPID=HTT\tGT:REPCN\t0/1:19/45\t0/0:19/19",
    "chr4\t5000000\t.\tA\t<INS>,G\t.\tPASS\tSVTYPE=INS\tGT:REPCN\t1/2:.\t0/0:.",
]

# stranger 0.10.2's annotation of DRAGEN's NA12878 ATXN7 record, and of the same
# file's HTT record with a 45-repeat allele planted (2026-11-17).
STRANGER_INFO = {
    "ATXN7": "STR_STATUS=normal;STR_NORMAL_MAX=19;STR_PATHOLOGIC_MIN=36;Disease=SCA7;InheritanceMode=AD;"
             "DisplayRU=CAG;Source=GeneReviews;SourceId=NBK535148",
    "HTT": "STR_STATUS=full_mutation;STR_NORMAL_MAX=34;STR_PATHOLOGIC_MIN=36;Disease=Huntington;InheritanceMode=AD;"
           "DisplayRU=CAG;Source=GeneReviews;SourceId=NBK1305",
}


@pytest.fixture
def vcf(tmp_path) -> Path:
    plain = tmp_path / "run.vcf"
    plain.write_text(HEADER + "\n".join(RECORDS) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", "-f", f"{plain}.gz"], check=True)
    return tmp_path / "run.vcf.gz"


def ids(path: Path) -> list[str]:
    out = subprocess.run(["bcftools", "query", "-f", "%ID\\n", str(path)], capture_output=True, text=True, check=True)
    return out.stdout.split()


def test_structural_records_are_split_tagged_and_exclude_repeats_and_small_changes(vcf, tmp_path):
    out = tmp_path / "sv.vcf.gz"

    count = structural.select(vcf, out, structural.SV_EXPRESSION, tmp_path)

    assert count == 2
    assert ids(out) == ["chr3|90000000|N|<DEL>|90005000", "chr4|5000000|A|<INS>|."]


def test_repeat_records_are_the_probands_alone(vcf, tmp_path):
    out = tmp_path / "str.vcf.gz"

    assert structural.select(vcf, out, structural.STR_EXPRESSION, tmp_path, sample="kid") == 2
    samples = subprocess.run(["bcftools", "query", "-l", str(out)], capture_output=True, text=True, check=True).stdout.split()
    assert samples == ["kid"]
    assert ids(out) == ["chr3|63912684|G|<STR12>|63912714", "chr4|3074876|C|<STR45>|3074933"]


def fake_tool(path: Path, body: str) -> Path:
    path.write_text("#!/bin/bash\n" + body + "\nexit 0\n")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def fake_stranger(tmp_path) -> Path:
    # Reads the VCF it is given and appends stranger's INFO to each record by REPID.
    script = tmp_path / "fake_stranger.py"
    script.write_text(
        "import gzip, sys\n"
        f"info = {STRANGER_INFO!r}\n"
        "for line in gzip.open(sys.argv[-1], 'rt'):\n"
        "    if line.startswith('#'):\n        sys.stdout.write(line); continue\n"
        "    cols = line.rstrip('\\n').split('\\t')\n"
        "    repid = dict(x.split('=', 1) for x in cols[7].split(';') if '=' in x).get('REPID')\n"
        "    if repid in info:\n        cols[7] += ';REPID=' + repid + ';' + info[repid]\n"
        "    print('\\t'.join(cols))\n")
    return fake_tool(tmp_path / "stranger", f"python3 {script} \"$@\"")


def test_stranger_is_read_per_record_with_the_probands_repeat_counts(vcf, tmp_path):
    records = tmp_path / "str.vcf.gz"
    structural.select(vcf, records, structural.STR_EXPRESSION, tmp_path, sample="kid")

    found = structural.stranger(records, tmp_path, str(fake_stranger(tmp_path)))

    assert found["chr4|3074876|C|<STR45>|3074933"] == {
        "status": "full_mutation", "normal_max": 34, "pathologic_min": 36, "disease": "Huntington", "inheritance": "AD",
        "locus": "HTT", "repeat_unit": "CAG", "source": "GeneReviews", "source_id": "NBK1305", "repeat_units": "19/45"}
    assert found["chr3|63912684|G|<STR12>|63912714"]["status"] == "normal"


def test_a_run_without_annotsv_says_so_and_still_reads_the_repeats(vcf, tmp_path, monkeypatch):
    monkeypatch.setenv("STRANGER_BIN", str(fake_stranger(tmp_path)))
    monkeypatch.setenv("ANNOTSV_BIN", str(tmp_path / "no-annotsv"))

    result = structural.run(vcf, tmp_path / "work", "kid")

    assert "not installed" in result["receipt"]["annotsv"]["skipped"]
    assert result["receipt"]["stranger"]["statuses"] == {"normal": 1, "full_mutation": 1}
    rows = [json.loads(line) for line in Path(result["results_path"]).read_text().splitlines()]
    assert {row["id"] for row in rows} == {"chr3|63912684|G|<STR12>|63912714", "chr4|3074876|C|<STR45>|3074933"}


def test_the_endpoint_answers_for_a_missing_file(tmp_path):
    import main
    answer = TestClient(main.app).post("/variants/structural", headers=SECRET,
                                       json={"vcf_path": str(tmp_path / "gone.vcf.gz"), "work_dir": str(tmp_path), "proband": "kid"}).json()
    assert answer["success"] is False and "no such VCF" in answer["error"]


FIXTURE = Path(__file__).parent / "fixtures" / "annotsv_na12878.tsv"


def test_annotsv_ranks_a_deletion_and_names_where_it_falls_in_each_gene():
    deletion = structural.read_annotsv(FIXTURE)["chr1|108190708|A|<DEL>|108194629"]

    assert deletion["class"] == "likely_pathogenic" and deletion["acmg_class"] == "4" and deletion["score"] == 0.9
    assert "2C-1 (SLC25A24, +0.90)" in deletion["criteria"]
    assert deletion["gene_symbols"] == ["SLC25A24"]
    assert deletion["genes"][0] == {
        "gene": "SLC25A24", "location": "txStart-intron1", "cds_percent": 9.0, "morbid": True,
        "omim_phenotype": "Fontaine progeroid syndrome, 612289 (3) AD", "gencc": ["Strong", "Supportive"],
        "gencc_disease": "Fontaine progeroid syndrome"}
    # The same deletion is in 40.8% of people in AnnotSV's own benign sources,
    # which is why its ranking is shown beside EUGLID's and decides nothing.
    assert deletion["benign"]["af_max"] == 0.408
    assert "breakend" not in deletion


def test_a_breakend_pair_keeps_its_breakpoint_genes_but_not_a_copy_number_ranking():
    pair = structural.read_annotsv(FIXTURE)["chr6|31984683|G|GT[chr6:32023790[|."]

    # AnnotSV read the pair as a deletion of C4A..C4B and ranked it class 4.
    assert pair["sv_type"] == "DEL" and pair["breakend"] is True
    assert not {"class", "acmg_class", "score", "criteria", "pathogenic"} & pair.keys()
    assert pair["gene_symbols"] == ["C4A", "C4B"]
    assert (pair["gene_count"], pair["genes_whole"]) == (2, 2)
    assert [gene["location"] for gene in pair["genes"]] == ["intron9-txEnd", "txStart-intron9"]


def test_an_insertion_and_an_inversion_are_not_ranked_and_name_their_genes():
    readings = structural.read_annotsv(FIXTURE)
    insertion, inversion = readings["chr1|789481|G|<INS>|789481"], readings["chr1|6558910|G|G]chr1:6559723]|."]

    assert insertion["sv_type"] == "INS" and "class" not in insertion and "acmg_class" not in insertion
    assert insertion["genes"] == [{"gene": "LINC01409", "location": "intron2-intron2", "cds_percent": 0.0}]
    assert inversion["sv_type"] == "INV" and inversion["benign"] == {"kind": "inv", "sources": ["IMH"], "af_max": 0.1418}


def test_a_table_without_annotsvs_columns_is_a_failure_not_an_empty_answer(tmp_path):
    table = tmp_path / "annotsv.tsv"
    table.write_text("AnnotSV_ID\tSV_type\tID\n1_1_2_DEL_1\tDEL\tx\n")

    with pytest.raises(structural.StructuralFailed, match="lacks"):
        structural.read_annotsv(table)
