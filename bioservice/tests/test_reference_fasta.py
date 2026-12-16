"""Coverage for the per-genome reference FASTA writer.

Drives real bgzip and samtools, because the point of the file is that
`samtools faidx` can seek into it later — a mocked htslib would assert nothing
about that. Skips when the tools are absent (see conftest: EUGLID_REQUIRE_TOOLS=1
turns the skip into a failure on a host that is supposed to have them).
"""
import gzip
import shutil
import subprocess

import pytest

from services.reference_fasta import ReferenceFastaError, write_reference_fasta
from variants import binaries

pytestmark = pytest.mark.skipif(
    not all(shutil.which(binaries.resolve(tool)) or binaries.available(tool)[0]
            for tool in ("bgzip", "samtools")),
    reason="bgzip and samtools are needed to write and index a reference FASTA",
)


def _fna(tmp_path, name, accession, sequence, width=60, description="test chromosome"):
    """An NCBI-shaped single-record FASTA: accession plus description, fixed wrap."""
    path = tmp_path / name
    lines = [sequence[i:i + width] for i in range(0, len(sequence), width)]
    path.write_text(f">{accession} {description}\n" + "\n".join(lines) + "\n", encoding="utf-8")
    return str(path)


def _faidx(gz_path, region):
    out = subprocess.run(
        [binaries.resolve("samtools"), "faidx", gz_path, region],
        capture_output=True, text=True, check=True,
    )
    return "".join(out.stdout.splitlines()[1:])


def test_writes_one_indexed_fasta_named_by_chromosome_accession(tmp_path):
    chr1 = "ACGT" * 40          # 160 bp, wraps over three lines at 60
    chr2 = "TTGCA" * 20         # 100 bp
    contigs = [
        ("NC_000001.11", _fna(tmp_path, "chr1.fna", "NC_000001.11", chr1)),
        ("NC_000002.12", _fna(tmp_path, "chr2.fna", "NC_000002.12", chr2)),
    ]

    result = write_reference_fasta("GCF_TEST.1", contigs, str(tmp_path / "genome"))

    gz_path = result["reference_fasta_path"]
    assert gz_path.endswith("GCF_TEST.1.fna.gz")
    assert result["reference_fai_path"] == f"{gz_path}.fai"
    assert len(result["reference_fasta_md5"]) == 32

    # Records are named by the accession alone — that is what Rails passes to
    # faidx as the region — and the description is gone.
    with gzip.open(gz_path, "rt") as fh:
        headers = [line.strip() for line in fh if line.startswith(">")]
    assert headers == [">NC_000001.11", ">NC_000002.12"]

    # And the index can actually seek both contigs back out, whole and windowed.
    assert _faidx(gz_path, "NC_000001.11") == chr1
    assert _faidx(gz_path, "NC_000002.12") == chr2
    assert _faidx(gz_path, "NC_000001.11:1-4") == "ACGT"


def test_file_without_a_trailing_newline_does_not_swallow_the_next_header(tmp_path):
    path = tmp_path / "chr1.fna"
    path.write_text(">NC_000001.11 no trailing newline\nACGTACGT", encoding="utf-8")
    contigs = [
        ("NC_000001.11", str(path)),
        ("NC_000002.12", _fna(tmp_path, "chr2.fna", "NC_000002.12", "GGGGCCCC")),
    ]

    result = write_reference_fasta("GCF_TEST.2", contigs, str(tmp_path / "genome"))

    assert _faidx(result["reference_fasta_path"], "NC_000001.11") == "ACGTACGT"
    assert _faidx(result["reference_fasta_path"], "NC_000002.12") == "GGGGCCCC"


def test_refuses_and_leaves_nothing_behind_when_a_chromosome_file_is_missing(tmp_path):
    genome_dir = tmp_path / "genome"
    contigs = [
        ("NC_000001.11", _fna(tmp_path, "chr1.fna", "NC_000001.11", "ACGT" * 10)),
        ("NC_000002.12", str(tmp_path / "gone.fna")),
    ]

    with pytest.raises(ReferenceFastaError, match="gone from the work directory"):
        write_reference_fasta("GCF_TEST.3", contigs, str(genome_dir))

    # A half-written FASTA is worse than none: it would index cleanly and read
    # short, so nothing may survive the failure.
    assert not list(genome_dir.glob("*.fna.gz*"))


def test_refuses_a_file_holding_more_than_one_record(tmp_path):
    path = tmp_path / "two.fna"
    path.write_text(">NC_1.1 first\nACGT\n>NC_2.1 second\nTTTT\n", encoding="utf-8")

    with pytest.raises(ReferenceFastaError, match="more than one FASTA record"):
        write_reference_fasta("GCF_TEST.4", [("NC_1.1", str(path))], str(tmp_path / "genome"))


def test_refuses_a_file_that_is_not_fasta(tmp_path):
    path = tmp_path / "notes.txt"
    path.write_text("ACGTACGT\n", encoding="utf-8")

    with pytest.raises(ReferenceFastaError, match="does not start with a FASTA header"):
        write_reference_fasta("GCF_TEST.5", [("NC_1.1", str(path))], str(tmp_path / "genome"))


def test_refuses_when_there_are_no_contigs(tmp_path):
    with pytest.raises(ReferenceFastaError, match="no contigs"):
        write_reference_fasta("GCF_TEST.6", [], str(tmp_path / "genome"))
