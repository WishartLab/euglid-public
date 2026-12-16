"""The inputs normalization takes beyond a plain VCF: gVCFs, symbolic and
breakend records, companion copy-number/structural files, the chrX sex check,
and GRCh37 files lifted to GRCh38.

These run bcftools for real, against small files and a small reference written
here. The liftover tests need the liftover env and the GRCh37 FASTAs, and skip
where those are not provisioned.
"""
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from pipelines import vcf_normalize
from schemas import VcfNormalizeRequest
from tools import bcftools_liftover

pytestmark = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")

# 60 bases; chr1:11-20 is ACGTACGTAC, so a 4-base deletion there left-aligns.
SEQUENCE = "GGGGGGGGGGACGTACGTACCCCCCCCCCCAAAAATTTTTGGGGGCCCCCAAAAATTTTT"


@pytest.fixture
def fasta(tmp_path) -> Path:
    path = tmp_path / "ref.fa"
    path.write_text(">chr1\n" + SEQUENCE + "\n")
    Path(f"{path}.fai").write_text(f"chr1\t{len(SEQUENCE)}\t6\t{len(SEQUENCE)}\t{len(SEQUENCE) + 1}\n")
    return path


HEADER = [
    "##fileformat=VCFv4.2",
    f"##contig=<ID=chr1,length={len(SEQUENCE)}>",
    '##ALT=<ID=NON_REF,Description="any other allele">',
    '##ALT=<ID=DEL,Description="deletion">',
    '##ALT=<ID=INS,Description="insertion">',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="end">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="type">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="depth">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="quality">',
    '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="block minimum depth">',
]


def vcf(directory: Path, name: str, sample: str, *records: str, header=HEADER) -> Path:
    plain = directory / f"{name}.vcf"
    plain.write_text("\n".join([*header, f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}",
                                *records]) + "\n")
    out = directory / f"{name}.vcf.gz"
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(out), str(plain)], check=True)
    subprocess.run(["bcftools", "index", "-t", str(out)], check=True)
    plain.unlink()
    return out


def run(work: Path, *inputs, reference=None, **options):
    request = VcfNormalizeRequest(inputs=list(inputs), work_dir=str(work),
                                  reference=str(reference) if reference else None,
                                  check_ref=bool(reference), **options)
    result = vcf_normalize.run(request)
    manifest = json.loads(Path(result.manifest_path).read_text()) if result.success else None
    return result, manifest


def rows(path) -> list[list[str]]:
    out = subprocess.run(["bcftools", "view", "-H", str(path)], capture_output=True, text=True, check=True)
    return [line.split("\t") for line in out.stdout.splitlines()]


def base(position: int) -> str:
    return SEQUENCE[position - 1]


class TestGvcf:
    def gvcf(self, directory, name, sample, variant_gt="0/1"):
        """A block, a variant carrying <NON_REF>, then a second block."""
        return vcf(directory, name, sample,
                   f"chr1\t1\t.\t{base(1)}\t<NON_REF>\t.\tPASS\tEND=29\tGT:DP:GQ:MIN_DP\t0/0:30:40:25",
                   f"chr1\t30\t.\t{base(30)}\tG,<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t{variant_gt}:35:50",
                   f"chr1\t31\t.\t{base(31)}\t<NON_REF>\t.\tPASS\tEND=60\tGT:DP:GQ:MIN_DP\t0/0:30:40:25")

    def test_a_single_gvcf_keeps_its_variants_and_loses_its_blocks(self, tmp_path, fasta):
        result, manifest = run(tmp_path / "w", {"path": str(self.gvcf(tmp_path, "p", "P"))}, reference=fasta)

        assert result.success, result.error
        records = rows(manifest["normalized_path"])
        assert [(r[1], r[3], r[4]) for r in records] == [("30", base(30), "G")]
        assert manifest["receipt"]["gvcf"] == {"mode": "converted", "inputs": ["single"]}

    def test_deepvariant_style_star_blocks_are_recognised_without_a_header_declaration(self, tmp_path, fasta):
        header = [line for line in HEADER if "NON_REF" not in line]
        source = vcf(tmp_path, "dv", "DV",
                     f"chr1\t1\t.\t{base(1)}\t<*>\t0\t.\tEND=29\tGT:GQ:MIN_DP\t0/0:40:25",
                     f"chr1\t30\t.\t{base(30)}\tG,<*>\t50\tPASS\t.\tGT:DP:GQ\t1/1:35:50",
                     header=header)

        _, manifest = run(tmp_path / "w", {"path": str(source)}, reference=fasta)

        assert [(r[1], r[4]) for r in rows(manifest["normalized_path"])] == [("30", "G")]

    # The reason to accept gVCFs at all: at a site the proband carries, a parent's
    # block is a called 0/0 with its depth and quality, where a merge of plain
    # VCFs can only write ./. and every de novo stays unconfirmed.
    def test_a_trio_of_gvcfs_gives_the_parents_called_reference_genotypes(self, tmp_path, fasta):
        proband = self.gvcf(tmp_path, "p", "P")
        mother = vcf(tmp_path, "m", "M", f"chr1\t1\t.\t{base(1)}\t<NON_REF>\t.\tPASS\tEND=60\tGT:DP:GQ:MIN_DP\t0/0:30:40:25")
        father = vcf(tmp_path, "f", "F", f"chr1\t1\t.\t{base(1)}\t<NON_REF>\t.\tPASS\tEND=60\tGT:DP:GQ:MIN_DP\t0/0:28:45:22")

        result, manifest = run(tmp_path / "w", {"path": str(proband), "role": "proband"},
                               {"path": str(mother), "role": "mother"}, {"path": str(father), "role": "father"},
                               reference=fasta)

        assert result.success, result.error
        [site] = rows(manifest["normalized_path"])
        genotypes = [field.split(":")[0] for field in site[9:]]
        assert genotypes == ["0/1", "0/0", "0/0"]
        assert manifest["receipt"]["gvcf"]["mode"] == "merged"
        assert manifest["sample_roles"] == {"P": "proband", "M": "mother", "F": "father"}

    def test_a_trio_mixing_gvcf_and_vcf_converts_the_gvcf_and_keeps_silence_a_no_call(self, tmp_path, fasta):
        proband = self.gvcf(tmp_path, "p", "P")
        mother = vcf(tmp_path, "m", "M", f"chr1\t40\t.\t{base(40)}\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50")
        father = vcf(tmp_path, "f", "F", f"chr1\t40\t.\t{base(40)}\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:50")

        result, manifest = run(tmp_path / "w", {"path": str(proband), "role": "proband"},
                               {"path": str(mother), "role": "mother"}, {"path": str(father), "role": "father"},
                               reference=fasta)

        assert result.success, result.error
        site = next(r for r in rows(manifest["normalized_path"]) if r[1] == "30")
        assert [field.split(":")[0] for field in site[9:]] == ["0/1", "./.", "./."]
        assert manifest["receipt"]["gvcf"]["mode"] == "converted"
        assert manifest["receipt"]["gvcf"]["inputs"] == ["proband"]


class TestSymbolic:
    # DRAGEN writes N as a copy-number call's padding base, which the strict REF
    # check refused outright; a breakend's ALT is not sequence at all.
    def test_copy_number_and_breakend_records_pass_with_their_ref_base_set(self, tmp_path, fasta):
        source = vcf(tmp_path, "cnv", "S",
                     f"chr1\t12\t.\tN\t<DEL>\t40\tPASS\tSVTYPE=CNV;END=20\tGT\t0/1",
                     f"chr1\t25\tbnd1\t{base(25)}\t{base(25)}[chr1:50[\t40\tPASS\tSVTYPE=BND\tGT\t0/1",
                     f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT\t0/1")

        result, manifest = run(tmp_path / "w", {"path": str(source)}, reference=fasta)

        assert result.success, result.error
        by_pos = {r[1]: r for r in rows(manifest["normalized_path"])}
        assert by_pos["12"][3:5] == [base(12), "<DEL>"]  # REF set, never moved
        assert by_pos["12"][2] == f"chr1:12:{base(12)}:<DEL>:20"
        assert by_pos["25"][4] == f"{base(25)}[chr1:50["
        assert manifest["receipt"]["symbolic"] == 2

    def test_a_record_holding_a_sequence_and_a_symbolic_allele_sends_each_where_it_belongs(self, tmp_path, fasta):
        # TACG>T at 14 left-aligns; the <NON_REF> beside it is dropped.
        source = vcf(tmp_path, "mixed", "S",
                     f"chr1\t14\t.\tTACGT\tT,<NON_REF>\t50\tPASS\t.\tGT\t1/2")

        _, manifest = run(tmp_path / "w", {"path": str(source)}, reference=fasta)

        [record] = rows(manifest["normalized_path"])
        assert [record[1], record[3], record[4]] == ["10", "GACGT", "G"]
        assert "OLD_REC=chr1|14|TACGT|T,<NON_REF>|1" in record[7]


class TestCompanions:
    def test_a_companion_beside_a_single_file_joins_it_with_the_sample_matched_by_name(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", "S1", f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT\t0/1")
        cnv = vcf(tmp_path, "cnv", "S1", "chr1\t12\t.\tN\t<DEL>\t40\tPASS\tSVTYPE=CNV;END=20\tGT\t0/1")

        result, manifest = run(tmp_path / "w", {"path": str(main), "structural_paths": [str(cnv)]},
                               reference=fasta)

        assert result.success, result.error
        assert [r[4] for r in rows(manifest["normalized_path"])] == ["<DEL>", "G"]
        assert manifest["receipt"]["structural"]["files"] == [
            {"file": "cnv.vcf.gz", "samples": {"S1": "S1"}, "records": 1}]

    def test_a_companion_that_declares_no_contigs_reads_them_from_an_index(self, tmp_path, fasta):
        # DRAGEN's repeats VCF has no ##contig lines and arrives without its index.
        main = vcf(tmp_path, "main", "S1", f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT\t0/1")
        bare = [line for line in HEADER if not line.startswith("##contig")]
        repeats = vcf(tmp_path, "repeats", "S1", "chr1\t12\t.\tN\t<DEL>\t40\tPASS\tSVTYPE=CNV;END=20\tGT\t0/1",
                      header=bare)
        Path(f"{repeats}.tbi").unlink()

        result, manifest = run(tmp_path / "w", {"path": str(main), "structural_paths": [str(repeats)]},
                               reference=fasta)

        assert result.success, result.error
        assert [r[4] for r in rows(manifest["normalized_path"])] == ["<DEL>", "G"]
        assert manifest["receipt"]["structural"]["files"] == [
            {"file": "repeats.vcf.gz", "samples": {"S1": "S1"}, "records": 1}]
        assert not Path(f"{repeats}.tbi").exists()  # the submitter's directory is left alone

    def test_one_sample_on_each_side_is_matched_whatever_its_name(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", "PATIENT", f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT\t0/1")
        cnv = vcf(tmp_path, "cnv", "sample_1", "chr1\t12\t.\tN\t<DEL>\t40\tPASS\tSVTYPE=CNV;END=20\tGT\t0/1")

        _, manifest = run(tmp_path / "w", {"path": str(main), "structural_paths": [str(cnv)]}, reference=fasta)

        columns = subprocess.run(["bcftools", "query", "-l", manifest["normalized_path"]],
                                 capture_output=True, text=True, check=True).stdout.split()
        assert columns == ["PATIENT"]

    def test_a_companion_naming_a_sample_the_main_file_lacks_is_refused(self, tmp_path, fasta):
        main = vcf(tmp_path, "main", "A", f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT\t0/1")
        header = HEADER[:-4] + ['##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">']
        cnv = tmp_path / "two.vcf"
        cnv.write_text("\n".join([*header, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tZ",
                                  "chr1\t12\t.\tN\t<DEL>\t40\tPASS\tSVTYPE=CNV;END=20\tGT\t0/1\t0/0"]) + "\n")

        result, _ = run(tmp_path / "w", {"path": str(main), "structural_paths": [str(cnv)]}, reference=fasta)

        assert not result.success
        assert "names sample(s) Z, which the main file does not have" in result.error

    # One row per event, with every carrier's genotype: a CNV two people share is
    # one allele, and two that only start at the same base are two.
    def test_a_trio_shares_a_call_two_people_carry_and_keeps_apart_two_that_end_differently(
            self, tmp_path, fasta):
        site = f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT"
        files = {}
        for role, sample, ends in (("proband", "P", (20, 40)), ("mother", "M", (20,)), ("father", "F", (45,))):
            main = vcf(tmp_path, f"{role}_main", sample, f"{site}\t0/1")
            cnv = vcf(tmp_path, f"{role}_cnv", sample,
                      *(f"chr1\t12\t.\tN\t<DEL>\t40\tPASS\tSVTYPE=CNV;END={end}\tGT\t0/1" for end in ends))
            files[role] = {"path": str(main), "role": role, "structural_paths": [str(cnv)]}

        result, manifest = run(tmp_path / "w", *files.values(), reference=fasta)

        assert result.success, result.error
        deletions = {r[7].split("END=")[1].split(";")[0]: [g.split(":")[0] for g in r[9:]]
                     for r in rows(manifest["normalized_path"]) if r[4] == "<DEL>"}
        assert deletions == {"20": ["0/1", "0/1", "./."], "40": ["0/1", "./.", "./."],
                             "45": ["./.", "./.", "0/1"]}


class TestReferenceSegments:
    """A parent's own copy-number file covering a child's whole event with a
    copy-neutral segment (DRAGEN's reference block) makes that parent's no-call
    there a reference call, flagged EUGLID_REF. The NeWGS CELF4 check (3 December)
    read every DRAGEN copy-number de novo as unconfirmed without it."""

    # The test reference is 60 bases, so the files state DRAGEN's floor scaled
    # down: events of 10 bases or more are within the caller's sight.
    FLOOR = '##FILTER=<ID=cnvLength,Description="CNV with length below 10">'

    def deletion(self, end=30):
        return f"chr1\t12\t.\tN\t<DEL>\t40\tPASS\tSVTYPE=CNV;END={end}\tGT\t0/1"

    def cnv(self, directory, name, sample, *records, floor=True):
        return vcf(directory, name, sample, *records, header=[*HEADER, self.FLOOR] if floor else HEADER)

    @staticmethod
    def block(start, end):
        return f"chr1\t{start}\tDRAGEN:REF:chr1:{start}-{end}\tN\t.\t98\tPASS\tEND={end}\tGT\t./."

    def genotypes(self, manifest):
        return {r[2] if r[2] != "." else r[1]: (r[8], r[9:]) for r in rows(manifest["normalized_path"])
                if r[4] == "<DEL>"}

    def test_a_trio_parent_whose_block_covers_the_deletion_is_called_reference(self, tmp_path, fasta):
        site = f"chr1\t40\t.\t{base(40)}\tG\t50\tPASS\t.\tGT"
        files = {}
        companions = {"proband": [self.deletion()],
                      "mother": [self.block(1, 55)],                          # one block over 13-30
                      "father": [self.block(1, 20), self.block(21, 55)]}      # split inside it
        for role, sample in (("proband", "P"), ("mother", "M"), ("father", "F")):
            main = vcf(tmp_path, f"{role}_main", sample, f"{site}\t0/1")
            cnv = self.cnv(tmp_path, f"{role}_cnv", sample, *companions[role])
            files[role] = {"path": str(main), "role": role, "structural_paths": [str(cnv)]}

        result, manifest = run(tmp_path / "w", *files.values(), reference=fasta)

        assert result.success, result.error
        [(fmt, calls)] = self.genotypes(manifest).values()
        assert fmt == "GT:EUGLID_REF"
        assert calls == ["0/1:.", "0/0:1", "./.:."]   # proband, mother (covered), father (split)
        filled = manifest["receipt"]["structural"]["reference_segments"]["filled"]
        assert filled == {"M": 1, "F": 0}   # the proband's file holds no reference blocks

    def test_beside_a_single_file_each_parent_companion_fills_its_own_column(self, tmp_path, fasta):
        header = HEADER
        main = tmp_path / "trio.vcf"
        main.write_text("\n".join([*header, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tM\tF",
                                   f"chr1\t40\t.\t{base(40)}\tG\t50\tPASS\t.\tGT\t0/1\t0/0\t0/1"]) + "\n")
        subprocess.run(["bcftools", "view", "-Oz", "-o", f"{main}.gz", str(main)], check=True)
        subprocess.run(["bcftools", "index", "-t", f"{main}.gz"], check=True)
        proband = self.cnv(tmp_path, "p_cnv", "P", self.deletion())
        mother = self.cnv(tmp_path, "m_cnv", "M", self.block(1, 55))
        father = self.cnv(tmp_path, "f_cnv", "F", self.block(1, 55), floor=False)   # DRAGEN's 10 kb

        result, manifest = run(tmp_path / "w", {"path": f"{main}.gz",
                                                "structural_paths": [str(proband), str(mother), str(father)]},
                               reference=fasta)

        assert result.success, result.error
        [(_, calls)] = self.genotypes(manifest).values()
        # The father's file states no floor, so DRAGEN's 10 kb applies, and an
        # 18 bp deletion is below what his caller could have seen: left a no-call.
        assert [c.split(":")[0] for c in calls] == ["0/1", "0/0", "./."]
        assert [c.split(":")[1] for c in calls] == [".", "1", "."]


class TestDepthCheck:
    """A structural-variant caller's large DEL/DUP that the carrier's own
    copy-number file calls copy-neutral is read as reference (EUGLID_REF): the
    CEPH example's 54.7 Mb chr3 Manta duplication over DRAGEN's copy-neutral
    segments. The 60-base test reference scales the 100 kb minimum to 10."""

    FLOOR = '##FILTER=<ID=cnvLength,Description="CNV with length below 10">'
    DUP_HEADER = [*HEADER, '##ALT=<ID=DUP,Description="duplication">',
                  '##FORMAT=<ID=PR,Number=.,Type=Integer,Description="paired reads">']

    @pytest.fixture(autouse=True)
    def small_minimum(self, monkeypatch):
        monkeypatch.setattr(vcf_normalize, "DEPTH_CHECK_MIN", 10)

    def block(self, start, end):
        return f"chr1\t{start}\tDRAGEN:REF:chr1:{start}-{end}\tN\t.\t98\tPASS\tEND={end}\tGT\t./."

    def gain(self, start, end):
        return f"chr1\t{start}\tDRAGEN:GAIN:chr1:{start}-{end}\tN\t<DUP>\t98\tPASS\tSVTYPE=CNV;END={end}\tGT\t0/1"

    def manta(self, directory, name, *records):
        return vcf(directory, name, "P", *records, header=self.DUP_HEADER)

    def dup(self, start=12, end=50, genotype="0/1:238:3,9"):
        return f"chr1\t{start}\tMantaDUP:TANDEM:1\tN\t<DUP:TANDEM>\t238\tPASS\tSVTYPE=DUP;END={end}\tGT:GQ:PR\t{genotype}"

    def calls(self, manifest):
        # Normalization names each structural record CHROM:POS:REF:ALT:END.
        return {int(r[1]): (r[8], r[9]) for r in rows(manifest["normalized_path"]) if r[4] == "<DUP:TANDEM>"}

    def submit(self, tmp_path, fasta, cnv_records, manta_records):
        site = f"chr1\t40\t.\t{base(40)}\tG\t50\tPASS\t.\tGT\t0/1"
        main = vcf(tmp_path, "main", "P", site)
        cnv = vcf(tmp_path, "cnv", "P", *cnv_records, header=[*HEADER, self.FLOOR])
        manta = self.manta(tmp_path, "manta", *manta_records)
        return run(tmp_path / "w", {"path": str(main), "structural_paths": [str(cnv), str(manta)]}, reference=fasta)

    def test_a_large_duplication_over_copy_neutral_segments_is_read_as_reference(self, tmp_path, fasta):
        # Two segments, split at 30, cover 12-50 whole: the copy-number caller saw no gain.
        result, manifest = self.submit(tmp_path, fasta, [self.block(1, 30), self.block(31, 55)], [self.dup()])

        assert result.success, result.error
        fmt, call = self.calls(manifest)[12]
        assert fmt == "GT:GQ:PR:EUGLID_REF"
        assert call == "0/0:.:3,9:1"   # read counts kept, quality cleared
        assert manifest["receipt"]["structural"]["depth_check"]["read_as_reference"] == {"P": 1}

    def test_a_duplication_the_copy_number_file_calls_a_gain_is_kept(self, tmp_path, fasta):
        result, manifest = self.submit(tmp_path, fasta, [self.block(1, 11), self.gain(12, 50), self.block(51, 55)],
                                       [self.dup()])

        assert result.success, result.error
        fmt, call = self.calls(manifest)[12]
        assert call.split(":")[0] == "0/1"
        assert manifest["receipt"]["structural"]["depth_check"]["read_as_reference"] == {"P": 0}

    def test_short_calls_and_partly_covered_ones_are_left_alone(self, tmp_path, fasta, monkeypatch):
        # 12-50 is 39 bases; copy-neutral over 12-35 only is 62%, under the 80% rule.
        result, manifest = self.submit(tmp_path, fasta, [self.block(1, 35)],
                                       [self.dup(), self.dup(start=52, end=58)])

        assert result.success, result.error
        calls = self.calls(manifest)
        assert calls[12][1].split(":")[0] == "0/1"
        assert calls[52][1].split(":")[0] == "0/1"   # 6 bases: under the minimum


class TestSexCheck:
    HEADER_X = ["##fileformat=VCFv4.2", "##contig=<ID=chrX,length=156040895>",
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">']

    def chrx(self, directory, name, genotype_for):
        plain = directory / f"{name}.vcf"
        lines = [*self.HEADER_X, f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}"]
        lines += [f"chrX\t{3_000_000 + i * 100}\t.\tA\tG\t50\tPASS\t.\tGT\t{genotype_for(i)}" for i in range(1200)]
        plain.write_text("\n".join(lines) + "\n")
        return plain

    @pytest.mark.parametrize("name, genotype_for, call", [
        ("diploid_male", lambda i: "1/1" if i % 40 else "0/1", "male"),   # DeepVariant-style
        ("haploid_male", lambda i: "1", "male"),                          # DRAGEN-style
        ("female", lambda i: "0/1" if i % 2 else "1/1", "female"),
    ])
    def test_reads_one_x_from_the_absence_of_heterozygous_calls(self, tmp_path, name, genotype_for, call):
        _, manifest = run(tmp_path / "w", {"path": str(self.chrx(tmp_path, name, genotype_for))})

        assert manifest["receipt"]["sex_check"]["samples"][name]["call"] == call

    def test_says_nothing_without_chrx_calls(self, tmp_path, fasta):
        source = vcf(tmp_path, "auto", "S", f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT\t0/1")
        _, manifest = run(tmp_path / "w", {"path": str(source)}, reference=fasta)
        assert "sex_check" not in manifest["receipt"]


class TestLiftover:
    def test_refuses_with_what_is_missing_when_this_host_cannot_lift(self, tmp_path, fasta, monkeypatch):
        monkeypatch.setenv("LIFTOVER_BCFTOOLS", str(tmp_path / "nowhere" / "bcftools"))
        source = vcf(tmp_path, "in", "S", f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT\t0/1")

        result, _ = run(tmp_path / "w", {"path": str(source)}, reference=fasta, source_build="GRCh37")

        assert not result.success
        assert "GRCh37 liftover is not set up on the bioservice host" in result.error
        assert "bcftools with the liftover plugin" in result.error

    def test_a_liftover_needs_the_reference(self):
        with pytest.raises(ValueError, match="needs the GRCh38 reference"):
            VcfNormalizeRequest(inputs=[{"path": "/a.vcf"}], work_dir="/w", check_ref=False,
                                source_build="GRCh37")


def _liftover_ready():
    from config import settings
    try:
        lift = bcftools_liftover.resolve(str(settings.reference_fasta_path))
    except bcftools_liftover.LiftoverUnavailable:
        return None
    return lift if Path(lift.b37_fasta).exists() and Path(lift.hg19_fasta).exists() else None


@pytest.mark.skipif(_liftover_ready() is None, reason="liftover env, GRCh37 FASTAs or chain not provisioned")
class TestLiftoverOnThisHost:
    def fetch(self, fasta, region):
        out = subprocess.run(["samtools", "faidx", fasta, region], capture_output=True, text=True,
                             check=True).stdout
        return "".join(out.splitlines()[1:]).upper()

    @pytest.mark.parametrize("naming", ["b37", "hg19"])
    def test_lifts_a_grch37_file_to_grch38_whichever_way_it_names_contigs(self, tmp_path, naming):
        from config import settings
        lift = _liftover_ready()
        contig = "20" if naming == "b37" else "chr20"
        source_fasta = lift.b37_fasta if naming == "b37" else lift.hg19_fasta
        positions = [1_000_000, 2_000_000, 30_000_000]
        records = []
        for pos in positions:
            ref = self.fetch(source_fasta, f"{contig}:{pos}-{pos}")
            alt = "A" if ref != "A" else "C"
            records.append(f"{contig}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t0/1")
        header = ["##fileformat=VCFv4.2", f"##contig=<ID={contig},length=63025520>",
                  "##reference=file:///refs/ucsc.hg19.fasta",
                  '##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">']
        source = vcf(tmp_path, "grch37", "S", *records, header=header)

        result, manifest = run(tmp_path / "w", {"path": str(source)},
                               reference=settings.reference_fasta_path, source_build="GRCh37")

        assert result.success, result.error
        lifted = rows(manifest["normalized_path"])
        assert len(lifted) == 3
        for record in lifted:
            assert record[0] == "chr20"
            assert record[3] == self.fetch(str(settings.reference_fasta_path), f"chr20:{record[1]}-{record[1]}")
        # Where each record sat in GRCh37, for the read view; not the source alleles.
        sources = []
        for record in lifted:
            info = dict(kv.split("=", 1) for kv in record[7].split(";") if "=" in kv)
            assert "SRC_REF_ALT" not in info
            sources.append((info["SRC_CHROM"], int(info["SRC_POS"])))
        assert sorted(sources) == [(contig, pos) for pos in positions]
        receipt = manifest["receipt"]["liftover"]["inputs"]["single"]
        assert receipt["lifted"] == 3 and receipt["rejected"] == 0
        assert receipt["source_position_tags"] == ["SRC_CHROM", "SRC_POS"]
        assert receipt["source_fasta"] == source_fasta
        header_out = subprocess.run(["bcftools", "view", "-h", manifest["normalized_path"]],
                                    capture_output=True, text=True, check=True).stdout
        assert "ucsc.hg19.fasta" not in header_out
        assert "##contig=<ID=chr20,length=64444167>" in header_out


class TestContigsOutsideTheReference:
    """A whole-genome callset has calls on decoys, unplaced and alt contigs that a
    reference of chr1-22, X, Y and M has no sequence for. `norm -f` stopped on the
    first of them (DRAGEN's whole-genome gVCFs of the CEPH trio, 2026-11-17)."""

    DECOY = "chr1_KI270706v1_random"
    HEADER = [line for line in HEADER if not line.startswith("##contig")] + [
        f"##contig=<ID=chr1,length={len(SEQUENCE)}>", "##contig=<ID=chr1_KI270706v1_random,length=175055>"]

    def test_a_file_loses_its_records_there_and_the_receipt_says_where(self, tmp_path, fasta):
        source = vcf(tmp_path, "p", "P",
                     f"chr1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:35:50",
                     f"{self.DECOY}\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:35:50",
                     header=self.HEADER)

        result, manifest = run(tmp_path / "w", {"path": str(source)}, reference=fasta)

        assert result.success, result.error
        assert [(r[0], r[1]) for r in rows(manifest["normalized_path"])] == [("chr1", "30")]
        assert manifest["receipt"]["outside_reference"] == {"contigs": [self.DECOY], "input_records": 1}

    def test_a_gvcf_trio_merges_only_the_contigs_the_reference_holds(self, tmp_path, fasta):
        def gvcf(name, sample, gt):
            return vcf(tmp_path, name, sample,
                       f"chr1\t1\t.\t{base(1)}\t<NON_REF>\t.\tPASS\tEND=29\tGT:DP:GQ:MIN_DP\t0/0:30:40:25",
                       f"chr1\t30\t.\t{base(30)}\tG,<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t{gt}:35:50",
                       f"chr1\t31\t.\t{base(31)}\t<NON_REF>\t.\tPASS\tEND=60\tGT:DP:GQ:MIN_DP\t0/0:30:40:25",
                       f"{self.DECOY}\t1\t.\tA\t<NON_REF>\t.\tPASS\tEND=500\tGT:DP:GQ:MIN_DP\t0/0:30:40:25",
                       header=self.HEADER)

        result, manifest = run(tmp_path / "w", {"path": str(gvcf("p", "P", "0/1")), "role": "proband"},
                               {"path": str(gvcf("m", "M", "0/0")), "role": "mother"},
                               {"path": str(gvcf("f", "F", "0/0")), "role": "father"}, reference=fasta)

        assert result.success, result.error
        [site] = rows(manifest["normalized_path"])
        assert [field.split(":")[0] for field in site[9:]] == ["0/1", "0/0", "0/0"]
        assert manifest["receipt"]["outside_reference"]["contigs"] == [self.DECOY]
        assert manifest["receipt"]["gvcf"]["contigs"] == 1

    # A file that names its contigs `1` against a `chr1` reference shares none
    # with it; it is left whole and refused as before, not emptied.
    def test_a_file_sharing_no_contig_with_the_reference_is_not_emptied(self, tmp_path, fasta):
        header = [line for line in HEADER if not line.startswith("##contig")] + [f"##contig=<ID=1,length={len(SEQUENCE)}>"]
        source = vcf(tmp_path, "p", "P", f"1\t30\t.\t{base(30)}\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:35:50",
                     header=header)

        result, _ = run(tmp_path / "w", {"path": str(source)}, reference=fasta)

        assert not result.success
        assert "outside_reference" not in (result.error or "")

