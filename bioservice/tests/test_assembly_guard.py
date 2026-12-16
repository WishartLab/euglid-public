"""Unit tests for the GRCh38-only genome-build guard.

`VCFileProcessor._detect_assembly` reads VCF header lines and reports the build
when there is a positive signal (contig lengths, or a reference/assembly
string), else None. `normalize_and_index_vcf` rejects anything that resolves to
a non-GRCh38 build before doing any heavy work.
"""
from __future__ import annotations

import pytest

from services.VCFileParser import VCFileProcessor as VP


def _hdr(*lines: str) -> list[str]:
    return [ln if ln.endswith("\n") else ln + "\n" for ln in lines]


# --- _detect_assembly ------------------------------------------------------

def test_detects_grch38_from_contig_lengths():
    hdr = _hdr(
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr2,length=242193529>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    )
    assert VP._detect_assembly(hdr) == "GRCh38"


def test_detects_grch37_from_contig_length_unprefixed_id():
    # 1000-Genomes style: contig ID "1", GRCh37 length.
    assert VP._detect_assembly(_hdr("##contig=<ID=1,length=249250621>")) == "GRCh37"


def test_detects_grch37_from_chrm_length():
    # hg19 chrM is 16571 (GRCh38 rCRS is 16569).
    assert VP._detect_assembly(_hdr("##contig=<ID=chrM,length=16571>")) == "GRCh37"


def test_detects_grch37_from_reference_string():
    assert VP._detect_assembly(_hdr("##reference=file:///refs/hg19.fa")) == "GRCh37"


def test_detects_grch38_from_reference_string():
    assert VP._detect_assembly(_hdr("##reference=GRCh38_full_analysis_set.fna")) == "GRCh38"


def test_detects_grch37_from_contig_assembly_attribute():
    hdr = _hdr("##contig=<ID=chr1,length=111,assembly=GRCh37>")
    assert VP._detect_assembly(hdr) == "GRCh37"


def test_unknown_build_returns_none():
    hdr = _hdr("##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    assert VP._detect_assembly(hdr) is None


def test_non_chromosome_contigs_are_ignored():
    # Scaffold-only header carries no per-build signal.
    hdr = _hdr("##contig=<ID=GL000207.1,length=4262>")
    assert VP._detect_assembly(hdr) is None


# --- normalize_and_index_vcf guard ----------------------------------------

def test_normalize_rejects_grch37(tmp_path):
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=hg19\n"
        "##contig=<ID=chr1,length=249250621>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tG\t.\t.\t.\n"
    )
    proc = VP(str(vcf))
    with pytest.raises(ValueError, match="GRCh38"):
        proc.normalize_and_index_vcf()


# --- T2T-CHM13 -------------------------------------------------------------
#
# A different assembly of the same genome, so chr1:1,000,000 is a real locus in
# both and not the same one. Before this table existed a CHM13 header matched
# nothing, detected as unknown, and was allowed through as GRCh38. Mirrors
# spec/services/assembly_guard_spec.rb — the two guards exist to agree.

def test_detects_chm13_from_contig_length():
    assert VP._detect_assembly(_hdr("##contig=<ID=chr1,length=248387328>")) == "T2T-CHM13"


def test_detects_chm13_from_reference_string():
    assert VP._detect_assembly(_hdr("##reference=file:///refs/chm13v2.0.fa")) == "T2T-CHM13"


def test_chm13_chrm_is_not_read_as_grch38():
    # CHM13v2.0 and GRCh38 both carry the rCRS at 16569, so chrM proves nothing
    # either way and is deliberately absent from the CHM13 table. chr9 has to be
    # what decides it.
    hdr = _hdr(
        "##contig=<ID=chrM,length=16569>",
        "##contig=<ID=chr9,length=150617247>",
    )
    assert VP._detect_assembly(hdr) == "T2T-CHM13"


def test_no_chromosome_length_is_shared_between_builds():
    """The assumption every one-contig detection rests on, asserted rather than
    trusted. This is what catches an added table that quietly collides."""
    from itertools import combinations

    tables = {
        "GRCh38": VP.GRCH38_CHROM_LENGTHS,
        "GRCh37": VP.GRCH37_CHROM_LENGTHS,
        "T2T-CHM13": VP.CHM13_CHROM_LENGTHS,
    }
    for (name_a, a), (name_b, b) in combinations(tables.items(), 2):
        shared = {k: v for k, v in a.items() if b.get(k) == v}
        assert not shared, f"{name_a} and {name_b} share {shared}"


def test_normalize_rejects_chm13(tmp_path):
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248387328>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t100\t.\tA\tG\t.\t.\t.\n"
    )
    proc = VP(str(vcf))
    with pytest.raises(ValueError, match="GRCh38"):
        proc.normalize_and_index_vcf()
