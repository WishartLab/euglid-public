"""Cut-short compressed uploads and header-only VCFs are refused in words
(services/upload_integrity.py), before any tool reads them: htslib only warns
on a truncated file and `bcftools norm` exits 0 on the part that is there."""
import gzip
import shutil
import subprocess
from pathlib import Path

import pytest

from pipelines import vcf_normalize
from schemas import VcfNormalizeRequest
from services.upload_integrity import (UploadIncomplete, check_intact, has_records, incomplete_message)

pytestmark = pytest.mark.skipif(shutil.which("bgzip") is None or shutil.which("bcftools") is None,
                                reason="no bgzip/bcftools on PATH")

HEADER = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n" \
         "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def records(count: int) -> str:
    return "".join(f"chr1\t{i + 1}\t.\tA\tG\t50\tPASS\tDP={i}\n" for i in range(count))


def bgzf(path: Path, text: str) -> Path:
    plain = path.with_suffix("")
    plain.write_text(text)
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    return path


def cut(path: Path, keep: float = 0.5) -> Path:
    data = path.read_bytes()
    out = path.with_name(f"cut_{path.name}")
    out.write_bytes(data[: int(len(data) * keep)])
    return out


def test_a_whole_bgzf_or_gzip_file_passes(tmp_path):
    whole = bgzf(tmp_path / "a.vcf.gz", HEADER + records(5000))
    plain_gzip = tmp_path / "b.vcf.gz"
    plain_gzip.write_bytes(gzip.compress((HEADER + records(5000)).encode()))
    text = tmp_path / "c.vcf"
    text.write_text(HEADER + records(3))

    for path in (whole, plain_gzip, text):
        check_intact(path)


@pytest.mark.parametrize("kind", ["bgzf", "gzip"])
def test_a_cut_short_file_is_refused_naming_its_part(tmp_path, kind):
    path = tmp_path / "a.vcf.gz"
    if kind == "bgzf":
        bgzf(path, HEADER + records(20000))
    else:
        path.write_bytes(gzip.compress((HEADER + records(20000)).encode()))

    with pytest.raises(UploadIncomplete) as refused:
        check_intact(cut(path), "The proband's VCF")

    assert str(refused.value) == incomplete_message("The proband's VCF")
    assert str(refused.value).startswith("The proband's VCF is incomplete:")
    assert "gzip -t" in str(refused.value)


def test_records_are_found_past_the_header_only_when_there_are_some(tmp_path):
    assert has_records(bgzf(tmp_path / "a.vcf.gz", HEADER + records(1)))
    assert not has_records(bgzf(tmp_path / "b.vcf.gz", HEADER))
    blank = tmp_path / "c.vcf"
    blank.write_text(HEADER + "\n\n")
    assert not has_records(blank)


def normalize(work: Path, *inputs):
    request = VcfNormalizeRequest(inputs=list(inputs), work_dir=str(work), check_ref=False)
    return vcf_normalize.run(request)


def test_normalization_refuses_a_truncated_vcf_before_any_tool_runs(tmp_path, monkeypatch):
    whole = bgzf(tmp_path / "a.vcf.gz", HEADER + records(20000))
    ran = []
    monkeypatch.setattr(vcf_normalize, "_local_source", lambda *args: ran.append(args))

    result = normalize(tmp_path / "work", {"path": str(cut(whole))})

    assert not result.success
    assert result.error.startswith("The VCF is incomplete:")
    assert ran == []
    assert not (tmp_path / "work").exists()


def test_normalization_names_the_trio_member_whose_file_is_cut_short(tmp_path):
    files = {role: bgzf(tmp_path / f"{role}.vcf.gz", HEADER.replace("INFO\n", f"INFO\tFORMAT\t{role}\n")
                        + "".join(f"chr1\t{i + 1}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n" for i in range(20000)))
             for role in ("proband", "mother", "father")}
    files["mother"] = cut(files["mother"])

    result = normalize(tmp_path / "work", *({"path": str(path), "role": role} for role, path in files.items()))

    assert not result.success
    assert result.error.startswith("The mother's VCF is incomplete:")


def test_normalization_refuses_a_vcf_with_no_records(tmp_path):
    result = normalize(tmp_path / "work", {"path": str(bgzf(tmp_path / "a.vcf.gz", HEADER))})

    assert not result.success
    assert result.error.startswith("The VCF has no variant records: it holds header lines only.")


def test_a_companion_file_with_no_calls_is_not_refused(tmp_path):
    """A CNV caller that found nothing wrote an empty VCF; that is an answer."""
    main = bgzf(tmp_path / "a.vcf.gz", HEADER.replace("INFO\n", "INFO\tFORMAT\tS1\n")
                + "chr1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
    empty_cnv = bgzf(tmp_path / "cnv.vcf.gz", HEADER.replace("INFO\n", "INFO\tFORMAT\tS1\n"))

    request = VcfNormalizeRequest(inputs=[{"path": str(main), "structural_paths": [str(empty_cnv)]}],
                                  work_dir=str(tmp_path / "work"), check_ref=False)
    pipeline = vcf_normalize._Pipeline(request, tmp_path / "work", None, None)

    pipeline._check_inputs()


def test_a_cut_short_genome_upload_is_refused_in_words_not_zlibs(tmp_path):
    from services.assembly_scan import scan_assembly
    sequence = "".join("ACGT"[(i * 7 + i // 3) % 4] for i in range(400_000))
    data = gzip.compress((">chr1\n" + "\n".join(sequence[i:i + 80] for i in range(0, len(sequence), 80))
                          + "\n").encode())
    path = tmp_path / "genome.fa.gz"
    path.write_bytes(data[: len(data) // 2])

    with pytest.raises(UploadIncomplete, match=r"^The genome file is incomplete:"):
        scan_assembly(path)
