"""tools/relatedness.py and POST /variants/relatedness. somalier is a stand-in
script that writes the real tool's tables: the rows below are somalier 0.3.7's
output for the CEPH trio's whole-genome VCF (NA12878 and her parents)."""
import stat
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from tools import relatedness

SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}

PAIRS = (
    "#sample_a\tsample_b\trelatedness\tibs0\tibs2\tconcordance\thets_a\thets_b\thets_ab\tshared_hets\t"
    "hom_alts_a\thom_alts_b\tshared_hom_alts\tn\tx_ibs0\tx_ibs2\texpected_relatedness\n"
    "NA12878\tNA12891\t0.505\t0\t6497\t0.227\t6754\t6716\t13003\t3281\t3226\t3261\t1480\t12938\t0\t98\t0.5\n"
    "NA12878\tNA12892\t0.502\t2\t6588\t0.235\t6754\t6739\t13106\t3296\t3226\t3269\t1475\t13104\t0\t94\t0.5\n"
    "NA12891\tNA12892\t0.012\t1332\t4177\t0.000\t6716\t6739\t12929\t2743\t3261\t3269\t533\t12952\t69\t39\t-1.0\n"
)
SAMPLES = (
    "#family_id\tsample_id\tpaternal_id\tmaternal_id\tsex\tphenotype\toriginal_pedigree_sex\tn_hom_ref\tn_het\t"
    "n_hom_alt\tn_unknown\tX_n\tX_hom_ref\tX_het\tX_hom_alt\tY_depth_mean\tY_n\n"
    "family\tNA12878\tNA12891\tNA12892\t2\t0\tfemale\t3445\t6754\t3226\t3959\t228\t53\t128\t47\t0.00\t0\n"
    "family\tNA12891\t0\t0\t1\t0\tmale\t3309\t6716\t3261\t4098\t227\t113\t0\t114\t19.00\t4\n"
    "family\tNA12892\t0\t0\t2\t0\tfemale\t3444\t6739\t3269\t3932\t223\t57\t114\t52\t0.00\t0\n"
)
TRIO = [{"name": "NA12878", "role": "proband", "sex": "female"},
        {"name": "NA12891", "role": "father", "sex": "male"},
        {"name": "NA12892", "role": "mother", "sex": None}]


@pytest.fixture
def host(tmp_path, monkeypatch):
    """A host with a stand-in somalier, its sites file and a reference."""
    fake = tmp_path / "somalier"
    fake.write_text(f"""#!/bin/sh
echo "somalier version: 0.3.7" >&2
case "$1" in
  extract)
    out="$3"; mkdir -p "$out"
    for s in NA12878 NA12891 NA12892; do : > "$out/$s.somalier"; done ;;
  relate)
    prefix="$5"
    cat > "$prefix.pairs.tsv" <<'TSV'
{PAIRS}TSV
    cat > "$prefix.samples.tsv" <<'TSV'
{SAMPLES}TSV
    ;;
esac
""")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("SOMALIER_BIN", str(fake))
    root = tmp_path / "catalogs"
    (root / "somalier").mkdir(parents=True)
    (root / relatedness.SITES).write_text("sites")
    reference = tmp_path / "GRCh38.fa"
    reference.write_text(">chr1\nA\n")
    monkeypatch.setattr(relatedness.settings, "variant_catalog_root", root)
    monkeypatch.setattr(relatedness.settings, "reference_fasta_path", reference)
    vcf = tmp_path / "trio.vcf.gz"
    vcf.write_bytes(b"")
    return vcf


def test_the_pedigree_names_the_parents_on_the_proband_row(tmp_path):
    ped = relatedness.write_ped(tmp_path / "family.ped", TRIO).read_text().splitlines()

    assert ped[0] == "family\tNA12878\tNA12891\tNA12892\t2\t0"
    assert ped[1] == "family\tNA12891\t0\t0\t1\t0"
    assert ped[2] == "family\tNA12892\t0\t0\t0\t0"   # sex unknown is 0, not a guess


def test_reads_every_pair_and_sample(host, tmp_path):
    result = relatedness.run(host, tmp_path / "work", TRIO)

    assert result["version"] == "0.3.7"
    pairs = {(p["sample_a"], p["sample_b"]): p for p in result["pairs"]}
    assert pairs[("NA12878", "NA12891")] == {
        "sample_a": "NA12878", "sample_b": "NA12891", "relatedness": 0.505, "ibs0": 0, "ibs2": 6497,
        "n": 12938, "x_ibs0": 0, "x_ibs2": 98, "expected_relatedness": 0.5}
    assert pairs[("NA12891", "NA12892")]["relatedness"] == 0.012
    assert pairs[("NA12891", "NA12892")]["expected_relatedness"] == -1.0
    father = next(s for s in result["samples"] if s["sample_id"] == "NA12891")
    assert (father["X_het"], father["X_hom_alt"], father["Y_n"]) == (0, 114, 4)
    assert (tmp_path / "work" / "family.ped").is_file()


def test_a_sample_somalier_did_not_extract_is_a_failure(host, tmp_path):
    with pytest.raises(relatedness.RelatednessFailed, match="wrote nothing for NA19240"):
        relatedness.run(host, tmp_path / "work", [*TRIO, {"name": "NA19240", "role": "sibling"}])


def test_a_host_without_somalier_or_its_sites_says_so(host, tmp_path, monkeypatch):
    monkeypatch.setenv("SOMALIER_BIN", str(tmp_path / "absent"))
    assert relatedness.run(host, tmp_path, TRIO) == {"skipped": "somalier is not installed on this host"}

    monkeypatch.delenv("SOMALIER_BIN")
    monkeypatch.setattr(relatedness, "CANDIDATE_SOMALIER", [])
    assert "not installed" in relatedness.run(host, tmp_path, TRIO)["skipped"]


def test_no_sites_file_is_a_skip(host, tmp_path, monkeypatch):
    monkeypatch.setattr(relatedness.settings, "variant_catalog_root", tmp_path / "nowhere")
    assert "sites file" in relatedness.run(host, tmp_path, TRIO)["skipped"]


def test_endpoint(host, tmp_path):
    from main import app

    client = TestClient(app)
    body = {"vcf_path": str(host), "work_dir": str(tmp_path / "work"), "samples": TRIO}
    answer = client.post("/variants/relatedness", json=body, headers=SECRET).json()
    assert answer["success"] and len(answer["pairs"]) == 3 and answer["skipped"] is None

    missing = client.post("/variants/relatedness", json={**body, "vcf_path": str(tmp_path / "none.vcf.gz")},
                          headers=SECRET).json()
    assert missing == {**missing, "success": False} and "no such VCF" in missing["error"]
    assert client.post("/variants/relatedness", json={**body, "samples": TRIO[:1]}, headers=SECRET).status_code == 422
