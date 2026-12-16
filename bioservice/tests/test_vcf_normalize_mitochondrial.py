"""A separate chrM VCF joined to its main file before normalization.

GATK's mitochondrial mode and TCAG's pipeline write chrM calls to their own
file (`*.mt.vcf.gz`). The pipeline joins it to the main VCF first, so every
later step sees one file. These run bcftools for real against small files and
a small chr1 + chrM reference written here.
"""
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from pipelines import vcf_normalize
from schemas import VcfNormalizeRequest

pytestmark = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")

CHR1 = "GGGGGGGGGGACGTACGTACCCCCCCCCCCAAAAATTTTTGGGGGCCCCCAAAAATTTTT"
CHRM = "GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCAT"


@pytest.fixture
def fasta(tmp_path) -> Path:
    path = tmp_path / "ref.fa"
    path.write_text(f">chr1\n{CHR1}\n>chrM\n{CHRM}\n")
    chr1_offset = len(">chr1\n")
    chrm_offset = chr1_offset + len(CHR1) + 1 + len(">chrM\n")
    Path(f"{path}.fai").write_text(
        f"chr1\t{len(CHR1)}\t{chr1_offset}\t{len(CHR1)}\t{len(CHR1) + 1}\n"
        f"chrM\t{len(CHRM)}\t{chrm_offset}\t{len(CHRM)}\t{len(CHRM) + 1}\n")
    return path


def header(*contigs: str) -> list[str]:
    lengths = {"chr1": len(CHR1), "chrM": len(CHRM)}
    return [
        "##fileformat=VCFv4.2",
        *(f"##contig=<ID={contig},length={lengths[contig]}>" for contig in contigs),
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">',
        '##FORMAT=<ID=AF,Number=A,Type=Float,Description="heteroplasmy">',
    ]


def vcf(directory: Path, name: str, samples, *records: str, contigs=("chr1", "chrM"), compress=True) -> Path:
    plain = directory / f"{name}.vcf"
    plain.write_text("\n".join([*header(*contigs),
                                "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                                           *samples]),
                                *records]) + "\n")
    if not compress:
        return plain
    out = directory / f"{name}.vcf.gz"
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(out), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", str(out)], check=True)
    plain.unlink()
    return out


def run(work: Path, *inputs, reference):
    request = VcfNormalizeRequest(inputs=list(inputs), work_dir=str(work), reference=str(reference))
    result = vcf_normalize.run(request)
    manifest = json.loads(Path(result.manifest_path).read_text()) if result.success else None
    return result, manifest


def rows(path) -> list[list[str]]:
    out = subprocess.run(["bcftools", "view", "-H", str(path)], capture_output=True, text=True, check=True)
    return [line.split("\t") for line in out.stdout.splitlines()]


def samples(path) -> list[str]:
    out = subprocess.run(["bcftools", "query", "-l", str(path)], capture_output=True, text=True, check=True)
    return out.stdout.split()


def genotypes(row: list[str]) -> list[str]:
    return [field.split(":")[0] for field in row[9:]]


def chr1_site(*gts: str) -> str:
    return f"chr1\t30\t.\t{CHR1[29]}\tG\t50\tPASS\t.\tGT\t" + "\t".join(gts)


def chrm_site(position: int, alt: str, *values: str) -> str:
    return f"chrM\t{position}\t.\t{CHRM[position - 1]}\t{alt}\t50\tPASS\t.\tGT:AF\t" + "\t".join(values)


class TestSingleFile:
    def test_the_chrm_file_joins_the_main_file_and_the_receipt_counts_it(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["P"], chr1_site("0/1"), contigs=("chr1",))
        mito = vcf(tmp_path, "sample.mt", ["P"], chrm_site(10, "C", "1/1:0.98"), chrm_site(20, "G", "0/1:0.3"),
                   contigs=("chrM",))

        result, manifest = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)},
                               reference=fasta)

        assert result.success, result.error
        out = rows(manifest["normalized_path"])
        assert [(r[0], r[1], genotypes(r)) for r in out] == [
            ("chr1", "30", ["0/1"]), ("chrM", "10", ["1/1"]), ("chrM", "20", ["0/1"])]
        # The chrM file's own FORMAT field survives the join.
        assert out[1][8].split(":") == ["GT", "AF"]
        assert manifest["receipt"]["mitochondrial"] == {
            "files": [{"file": "sample.mt.vcf.gz", "role": None, "records": 2}]}

    def test_several_samples_are_put_in_the_main_files_order_without_touching_info(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["C", "M", "F"], chr1_site("0/1", "0/0", "0/0"), contigs=("chr1",))
        # Mother, child, father: each genotype is distinct, so a wrong column shows.
        mito = vcf(tmp_path, "trio.mt", ["M", "C", "F"], chrm_site(10, "C", "1/1:1.0", "0/1:0.25", "0/0:0"),
                   contigs=("chrM",))

        result, manifest = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)},
                               reference=fasta)

        assert result.success, result.error
        path = manifest["normalized_path"]
        assert samples(path) == ["C", "M", "F"]
        site = next(r for r in rows(path) if r[0] == "chrM")
        assert genotypes(site) == ["0/1", "1/1", "0/0"]
        assert "AC=" not in site[7] and "AN=" not in site[7]

    def test_one_sample_on_each_side_is_matched_whatever_it_is_called(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["NEWGS01_C_00_0001"], chr1_site("0/1"), contigs=("chr1",))
        mito = vcf(tmp_path, "mt", ["proband_mito"], chrm_site(10, "C", "1/1:0.99"), contigs=("chrM",))

        result, manifest = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)},
                               reference=fasta)

        assert result.success, result.error
        assert samples(manifest["normalized_path"]) == ["NEWGS01_C_00_0001"]
        assert [r[0] for r in rows(manifest["normalized_path"])] == ["chr1", "chrM"]

    def test_different_people_are_refused(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["C", "M", "F"], chr1_site("0/1", "0/0", "0/0"), contigs=("chr1",))
        mito = vcf(tmp_path, "trio.mt", ["C", "M", "X"], chrm_site(10, "C", "1/1:1", "1/1:1", "1/1:1"),
                   contigs=("chrM",))

        result, _ = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)}, reference=fasta)

        assert not result.success
        assert "trio.mt.vcf.gz names sample(s) C, M, X" in result.error
        assert "main.vcf.gz C, M, F" in result.error
        assert "the same people, named the same way" in result.error

    def test_a_chrm_file_with_records_elsewhere_is_refused(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["P"], chr1_site("0/1"))
        mito = vcf(tmp_path, "mt", ["P"], chr1_site("0/1"), chrm_site(10, "C", "1/1:1"))

        result, _ = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)}, reference=fasta)

        assert not result.success
        assert result.error == ("the chrM file mt.vcf.gz has records on chr1; it should hold mitochondrial "
                                "(chrM) calls only.")

    def test_chrm_records_in_the_main_file_are_replaced_by_the_chrm_files(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["P"], chr1_site("0/1"), chrm_site(20, "G", "0/1:."))
        mito = vcf(tmp_path, "mt", ["P"], chrm_site(10, "C", "1/1:0.97"), contigs=("chrM",))

        result, manifest = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)},
                               reference=fasta)

        assert result.success, result.error
        assert [(r[0], r[1]) for r in rows(manifest["normalized_path"])] == [("chr1", "30"), ("chrM", "10")]
        assert manifest["receipt"]["mitochondrial"]["files"] == [
            {"file": "mt.vcf.gz", "role": None, "records": 1, "replaced_main_records": 1}]

    def test_an_empty_chrm_file_is_counted_and_otherwise_ignored(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["P"], chr1_site("0/1"))
        mito = vcf(tmp_path, "mt", ["P"], contigs=("chrM",))

        result, manifest = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)},
                               reference=fasta)

        assert result.success, result.error
        assert [(r[0], r[1]) for r in rows(manifest["normalized_path"])] == [("chr1", "30")]
        assert manifest["receipt"]["mitochondrial"]["files"] == [{"file": "mt.vcf.gz", "role": None, "records": 0}]

    def test_a_plain_text_chrm_file_is_accepted(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["P"], chr1_site("0/1"), contigs=("chr1",))
        mito = vcf(tmp_path, "sample.mt", ["P"], chrm_site(10, "C", "1/1:1"), contigs=("chrM",), compress=False)

        result, manifest = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(mito)},
                               reference=fasta)

        assert result.success, result.error
        assert [r[0] for r in rows(manifest["normalized_path"])] == ["chr1", "chrM"]
        assert manifest["receipt"]["mitochondrial"]["files"][0]["file"] == "sample.mt.vcf"

    def test_a_missing_chrm_file_is_refused_before_any_tool_runs(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", ["P"], chr1_site("0/1"))

        result, _ = run(tmp_path / "w", {"path": str(main), "mitochondrial_path": str(tmp_path / "gone.vcf.gz")},
                        reference=fasta)

        assert not result.success
        assert result.error.startswith("source VCF missing:")


class TestTrio:
    def test_each_persons_chrm_file_joins_their_vcf_before_the_merge(self, tmp_path, fasta):
        inputs = []
        for role, sample, gt, mt in (("proband", "P", "0/1", "1/1:0.99"), ("mother", "M", "0/0", "1/1:1"),
                                     ("father", "F", "0/1", None)):
            main = vcf(tmp_path, f"{role}_main", [sample], chr1_site(gt), contigs=("chr1",))
            # The father's chrM call is at another site, so the merged chrM:10 row
            # shows him as a no-call and the others with their own genotypes.
            site = chrm_site(10, "C", mt) if mt else chrm_site(20, "G", "0/1:0.4")
            mito = vcf(tmp_path, f"{role}_mt", [f"{sample}_mito"], site, contigs=("chrM",))
            inputs.append({"path": str(main), "role": role, "mitochondrial_path": str(mito)})

        result, manifest = run(tmp_path / "w", *inputs, reference=fasta)

        assert result.success, result.error
        out = {(r[0], r[1]): genotypes(r) for r in rows(manifest["normalized_path"])}
        assert out[("chrM", "10")] == ["1/1", "1/1", "./."]
        assert out[("chrM", "20")] == ["./.", "./.", "0/1"]
        assert manifest["sample_roles"] == {"P": "proband", "M": "mother", "F": "father"}
        assert [(f["role"], f["records"]) for f in manifest["receipt"]["mitochondrial"]["files"]] == [
            ("proband", 1), ("mother", 1), ("father", 1)]
