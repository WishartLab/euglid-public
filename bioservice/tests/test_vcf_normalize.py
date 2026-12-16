"""Human VCF normalization and trio merging (POST /process/vcf-normalize).

What is tested is bcftools' actual output, so those tests skip where the binary or
the GRCh38 reference is absent rather than faking it: a stub would assert only
that the stub matches the assumption.
"""
import gzip
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from config import settings
from pipelines import vcf_normalize
from schemas import VcfNormalizeRequest
from services import vcf_normalization

needs_bcftools = pytest.mark.skipif(shutil.which("bcftools") is None, reason="no bcftools on PATH")
REFERENCE = settings.reference_fasta_path
needs_reference = pytest.mark.skipif(not (REFERENCE and Path(REFERENCE).exists()),
                                     reason="no GRCh38 reference configured")


def write(path: Path, *lines: str) -> Path:
    path.write_text("\n".join(lines) + "\n")
    return path


def normalize(source: Path, work: Path, reference=None, check_ref=None):
    """Without a reference named, split without the REF check unless told otherwise,
    so a test that is not about the reference does not depend on this host having one."""
    req = VcfNormalizeRequest(inputs=[{"path": str(source)}], work_dir=str(work),
                              reference=str(reference) if reference else None,
                              check_ref=bool(reference) if check_ref is None else check_ref)
    result = vcf_normalize.run(req)
    manifest = json.loads(Path(result.manifest_path).read_text()) if result.success else None
    return result, manifest


def records(path) -> list[str]:
    return subprocess.run(["bcftools", "view", "-H", str(path)], capture_output=True, text=True,
                          check=True).stdout.splitlines()


@pytest.fixture
def current_bcftools(monkeypatch):
    monkeypatch.setattr(vcf_normalization, "bcftools_version", lambda: (1, 21))


class TestNormArgs:
    def test_splits_checks_ref_and_keeps_the_ad_sum_on_a_current_bcftools(self, current_bcftools):
        argv, notes = vcf_normalization.norm_args(reference="/ref/GRCh38.fa", old_rec_tag="OLD_REC",
                                                  has_ad=True)
        command = " ".join(argv)
        assert argv[:4] == ["bcftools", "norm", "-m", "-any"]
        assert "-c e -f /ref/GRCh38.fa" in command
        assert "--keep-sum AD" in command
        assert "--old-rec-tag OLD_REC" in command
        assert notes == []

    def test_omits_old_rec_tag_below_1_16_and_says_what_that_costs(self, monkeypatch):
        monkeypatch.setattr(vcf_normalization, "bcftools_version", lambda: (1, 13))
        argv, notes = vcf_normalization.norm_args(reference="/ref/GRCh38.fa", old_rec_tag="OLD_REC",
                                                  has_ad=True)
        assert "--old-rec-tag" not in argv
        assert "--keep-sum AD" in " ".join(argv)  # 1.12, still present
        assert "multi_allelic cannot be recovered" in "".join(notes)

    # Without a reference there is nothing to check REF against: the split is
    # representation-only, and the status has to say so.
    def test_drops_the_ref_check_when_no_reference_is_given(self, current_bcftools):
        argv, _ = vcf_normalization.norm_args(reference=None, old_rec_tag="OLD_REC")
        assert "-c" not in argv
        assert argv[2:4] == ["-m", "-any"]

    # bcftools exits rather than ignoring --keep-sum when there is no AD. There is
    # none to preserve, so withholding it is not a degradation.
    def test_withholds_keep_sum_on_a_file_without_ad_without_calling_it_degraded(
            self, current_bcftools, tmp_path):
        source = write(tmp_path / "sites.vcf", "##fileformat=VCFv4.2", "#CHROM\tPOS")
        argv, notes = vcf_normalization.norm_args(reference=None, old_rec_tag="OLD_REC", source=source)
        assert "--keep-sum" not in argv
        assert notes == []

    def test_threads_are_passed_through(self, current_bcftools):
        argv, _ = vcf_normalization.norm_args(reference=None, old_rec_tag="OLD_REC", threads=4)
        assert argv[-2:] == ["--threads", "4"]


class TestDeclaresAd:
    def test_true_when_the_header_declares_an_ad_format_field(self, tmp_path):
        path = write(tmp_path / "h.vcf", "##fileformat=VCFv4.2",
                     '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="ad">', "#CHROM\tPOS")
        assert vcf_normalization.declares_ad(path) is True

    def test_false_for_a_site_only_header(self, tmp_path):
        path = write(tmp_path / "h.vcf", "##fileformat=VCFv4.2", "#CHROM\tPOS")
        assert vcf_normalization.declares_ad(path) is False

    def test_false_for_a_look_alike_tag(self, tmp_path):
        path = write(tmp_path / "h.vcf", "##fileformat=VCFv4.2",
                     '##FORMAT=<ID=ADALL,Number=R,Type=Integer,Description="x">', "#CHROM\tPOS")
        assert vcf_normalization.declares_ad(path) is False


@needs_bcftools
class TestSingleFile:
    # chr1:1000100 GCG>G,GC against the real GRCh38 left-aligns to two rows at
    # 1000094 and 1000101. Only real sequence can prove that.
    @needs_reference
    def test_left_aligns_and_splits_keeping_the_original_record_in_info(self, tmp_path):
        source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2",
                       "##contig=<ID=chr1,length=248956422>",
                       '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">',
                       '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="ad">',
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
                       "chr1\t1000100\t.\tGCG\tG,GC\t50\tPASS\t.\tGT:AD\t1/2:5,30,25")

        result, manifest = normalize(source, tmp_path / "w", REFERENCE)

        assert result.success
        assert manifest["status"] == vcf_normalize.FAIL_CLOSED
        lines = records(manifest["normalized_path"])
        assert len(lines) == 2
        assert "1000094" in lines[0] and "1000101" in lines[1]
        # The reason --keep-sum is passed: 30/(30+30) = 0.5, not 30/(5+30).
        assert "30,30" in lines[0]
        assert "OLD_REC=chr1|1000100|GCG|G,GC" in "".join(lines)

    def test_leaves_the_submitted_file_untouched(self, tmp_path):
        source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2",
                       "##contig=<ID=chr1,length=248956422>",
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                       "chr1\t1000100\t.\tG\tA\t50\tPASS\t.")
        before = source.read_text()

        normalize(source, tmp_path / "w")

        assert source.read_text() == before

    def test_reports_split_no_reference_when_told_not_to_check_ref(self, tmp_path):
        source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2",
                       "##contig=<ID=chr1,length=248956422>",
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                       "chr1\t1000100\t.\tG\tA\t50\tPASS\t.")

        result, manifest = normalize(source, tmp_path / "w")

        assert result.manifest_path == str(tmp_path / "w" / "normalization.json")
        assert manifest["status"] == vcf_normalize.SPLIT_ONLY
        assert manifest["normalized_path"] == str(tmp_path / "w" / "normalized.vcf.gz")
        assert Path(f"{manifest['normalized_path']}.tbi").exists()
        receipt = manifest["receipt"]
        assert receipt["reference"] is None
        assert receipt["command"].startswith("bcftools norm")
        assert set(receipt) == {"status", "bcftools", "reference", "command", "degraded", "seconds"}

    # A REF that disagrees with the reference means the file does not describe
    # this genome. bcftools names the position, which the submitter needs.
    @needs_reference
    def test_refuses_a_file_whose_ref_disagrees_with_the_reference(self, tmp_path):
        source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2",
                       "##contig=<ID=chr1,length=248956422>",
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                       "chr1\t1000100\tTTTTTTTTTT\tTTTTTTTTTT\tA\t50\tPASS\t.")

        result, _ = normalize(source, tmp_path / "w", REFERENCE)

        assert not result.success
        assert result.error.startswith("bcftools failed (exit 255)")
        assert "Reference allele mismatch at chr1:1000100" in result.error
        assert not (tmp_path / "w" / "normalization.json").exists()

    def test_refuses_a_missing_source_rather_than_producing_an_empty_result(self, tmp_path):
        result, _ = normalize(tmp_path / "nope.vcf", tmp_path / "w")
        assert not result.success
        assert "source VCF missing" in result.error

    def test_refuses_a_named_reference_that_is_not_on_disk(self, tmp_path):
        source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT")
        result, _ = normalize(source, tmp_path / "w", tmp_path / "nope.fa")
        assert not result.success
        assert f"reference FASTA not found on the bioservice host: {tmp_path / 'nope.fa'}" in result.error

    # Rails names no reference: the pipeline host checks against its own, wherever
    # it keeps it, so the two hosts never have to agree on a path.
    def test_checks_ref_against_this_hosts_reference_when_none_is_named(self, tmp_path, monkeypatch):
        fasta = write(tmp_path / "tiny.fa", ">chr1", "ACGTACGTAC" * 6)
        monkeypatch.setattr(settings, "reference_fasta_path", fasta)
        source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=60>",
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                       "chr1\t5\t.\tA\tG\t50\tPASS\t.")

        result, manifest = normalize(source, tmp_path / "w", check_ref=True)

        assert result.success
        assert manifest["status"] == vcf_normalize.FAIL_CLOSED
        assert manifest["receipt"]["reference"] == str(fasta)

    # Never a quiet split-only: a REF nobody compared with GRCh38 is not one whose
    # annotations mean anything. Refused before any tool runs, for single files and
    # merges alike.
    @pytest.mark.parametrize("inputs", [1, 3])
    def test_refuses_when_this_host_has_no_reference(self, tmp_path, monkeypatch, inputs):
        monkeypatch.setattr(settings, "reference_fasta_path", tmp_path / "missing" / "GRCh38.fa")
        roles = ["proband", "mother", "father"]
        req = VcfNormalizeRequest(
            inputs=[{"path": str(tmp_path / f"{i}.vcf"), "role": roles[i] if inputs > 1 else None}
                    for i in range(inputs)],
            work_dir=str(tmp_path / "w"))

        result = vcf_normalize.run(req)

        assert not result.success
        assert str(tmp_path / "missing" / "GRCh38.fa") in result.error
        assert "REFERENCE_FASTA_PATH" in result.error
        assert not (tmp_path / "w").exists()

    # The advice used to tell a submitter with an undeclared FORMAT tag to add
    # ##contig lines, which they already had.
    def test_names_the_right_kind_of_missing_declaration_in_its_advice(self, tmp_path):
        source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2",
                       "##contig=<ID=chr1,length=248956422>",
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
                       "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:20")

        result, _ = normalize(source, tmp_path / "w")

        assert not result.success
        assert "##FORMAT / ##INFO header line" in result.error


@needs_bcftools
class TestMerge:
    HEADER = ["##fileformat=VCFv4.2", '##FILTER=<ID=PASS,Description="All filters passed">',
              "##contig=<ID=chr1,length=248956422>",
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']

    @pytest.fixture
    def sources(self, tmp_path):
        directory = tmp_path / "sources"
        directory.mkdir()
        return directory

    def sample(self, directory: Path, name: str, positions: dict[int, str], column: str = None,
               form: str = "bgzf") -> Path:
        """One single-sample file as uploaded: BGZF (what bgzip and callers write),
        plain text, or compressed with ordinary gzip."""
        plain = write(directory / f"{name}.vcf", *self.HEADER,
                      f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{column or name}",
                      *(f"chr1\t{pos}\t.\tA\tG\t100\tPASS\t.\tGT\t{gt}" for pos, gt in positions.items()))
        if form == "plain":
            return plain
        compressed = directory / f"{name}.vcf.gz"
        if form == "gzip":
            compressed.write_bytes(gzip.compress(plain.read_bytes()))
        else:
            subprocess.run(["bcftools", "view", "-Oz", "-o", str(compressed), str(plain)], check=True)
        plain.unlink()
        return compressed

    def trio(self, sources, form="bgzf"):
        # Proband carries both sites, the mother only 2000, the father neither.
        return [{"path": str(self.sample(sources, "PROBAND1", {1000: "0/1", 2000: "0/1"}, form=form)),
                 "role": "proband"},
                {"path": str(self.sample(sources, "MOTHER1", {2000: "0/1"}, form=form)), "role": "mother"},
                {"path": str(self.sample(sources, "FATHER1", {3000: "0/1"}, form=form)), "role": "father"}]

    def merge(self, inputs, work, **options):
        # The fixture's chr1:1000 is N in GRCh38, so these merges split without the
        # REF check unless a test names a reference.
        options.setdefault("check_ref", "reference" in options)
        result = vcf_normalize.run(VcfNormalizeRequest(inputs=inputs, work_dir=str(work), **options))
        manifest = json.loads(Path(result.manifest_path).read_text()) if result.success else None
        return result, manifest

    def test_produces_an_indexed_merged_vcf_and_maps_each_sample_to_its_role(self, sources, tmp_path):
        result, manifest = self.merge(self.trio(sources), tmp_path / "work")

        merged = manifest["normalized_path"]
        assert result.success
        assert merged == str(tmp_path / "work" / "merged.vcf.gz")
        assert Path(f"{merged}.tbi").exists()
        names = subprocess.run(["bcftools", "query", "-l", merged], capture_output=True, text=True,
                               check=True).stdout.split()
        assert names == ["PROBAND1", "MOTHER1", "FATHER1"]
        assert manifest["sample_roles"] == {"PROBAND1": "proband", "MOTHER1": "mother", "FATHER1": "father"}
        assert manifest["status"] == vcf_normalize.SPLIT_ONLY

    # Pipelines often call every file's sample the same thing. bcftools renames the
    # repeats, and the roles have to follow the renamed columns: keyed by the
    # inputs' own names, all three collapsed to one role on the proband's column.
    def test_matches_roles_to_merged_columns_when_files_share_a_sample_name(self, sources, tmp_path):
        inputs = [{"path": str(self.sample(sources, f"{role}_file", {1000: "0/1"}, column="SAMPLE1")),
                   "role": role}
                  for role in ("proband", "mother", "father")]

        _, manifest = self.merge(inputs, tmp_path / "work")

        columns = subprocess.run(["bcftools", "query", "-l", manifest["normalized_path"]],
                                 capture_output=True, text=True, check=True).stdout.split()
        assert columns == ["SAMPLE1", "2:SAMPLE1", "3:SAMPLE1"]
        assert manifest["sample_roles"] == {"SAMPLE1": "proband", "2:SAMPLE1": "mother",
                                            "3:SAMPLE1": "father"}

    # The upload form takes .vcf and .vcf.gz, and not every .vcf.gz is BGZF. Only
    # BGZF can be indexed, so anything else gets a BGZF copy in the work dir.
    @pytest.mark.parametrize("form", ["plain", "gzip"])
    @pytest.mark.parametrize("region", [None, "chr1:1-2500"])
    def test_merges_files_that_are_not_bgzf(self, sources, tmp_path, form, region):
        result, manifest = self.merge(self.trio(sources, form=form), tmp_path / "work", region=region)

        assert result.success, result.error
        positions = [line.split("\t")[1] for line in records(manifest["normalized_path"])]
        assert positions == (["1000", "2000"] if region else ["1000", "2000", "3000"])
        assert manifest["receipt"]["converted_to_bgzf"] == ["proband", "mother", "father"]
        assert not (tmp_path / "work" / "src0.vcf.gz").is_symlink()

    def test_links_a_bgzf_file_rather_than_copying_it(self, sources, tmp_path):
        _, manifest = self.merge(self.trio(sources), tmp_path / "work")

        assert (tmp_path / "work" / "src0.vcf.gz").is_symlink()
        assert "converted_to_bgzf" not in manifest["receipt"]

    # A retry finds the last attempt's link still in place. Writing the BGZF copy
    # through it would overwrite the submitter's own file.
    def test_never_writes_through_a_link_left_by_an_earlier_attempt(self, sources, tmp_path):
        inputs = self.trio(sources, form="plain")
        work = tmp_path / "work"
        work.mkdir()
        (work / "src0.vcf.gz").symlink_to(inputs[0]["path"])
        before = Path(inputs[0]["path"]).read_bytes()

        result, _ = self.merge(inputs, work)

        assert result.success, result.error
        assert Path(inputs[0]["path"]).read_bytes() == before

    # A site absent from a parent's file was never asserted, so it is ./., not 0/0.
    def test_fills_a_site_a_parent_never_asserted_with_a_no_call(self, sources, tmp_path):
        _, manifest = self.merge(self.trio(sources), tmp_path / "work")
        site = next(line for line in records(manifest["normalized_path"]) if "\t1000\t" in line)
        assert site.split("\t")[-3:] == ["0/1", "./.", "./."]

    def test_never_writes_beside_the_inputs_and_keeps_indexes_in_the_work_dir(self, sources, tmp_path):
        inputs = self.trio(sources)
        before = sorted(path.name for path in sources.iterdir())

        self.merge(inputs, tmp_path / "work")

        assert sorted(path.name for path in sources.iterdir()) == before
        work = {path.name for path in (tmp_path / "work").iterdir()}
        assert {"merged.vcf.gz", "src0.vcf.gz.tbi", "normalization.json"} <= work

    def test_restricts_the_merge_to_a_region(self, sources, tmp_path):
        _, manifest = self.merge(self.trio(sources), tmp_path / "work", region="chr1:1-1500")
        positions = [line.split("\t")[1] for line in records(manifest["normalized_path"])]
        assert positions == ["1000"]

    def test_refuses_a_reference_that_is_not_on_disk(self, sources, tmp_path):
        result, _ = self.merge(self.trio(sources), tmp_path / "work",
                               reference=str(tmp_path / "nope.fa"))
        assert not result.success
        assert "reference FASTA not found" in result.error


def test_refuses_to_assign_roles_to_columns_that_do_not_line_up(monkeypatch):
    names = {"merged.vcf.gz": ["A", "B"], "norm0.vcf.gz": ["A"], "norm1.vcf.gz": ["B"],
             "norm2.vcf.gz": ["C"]}
    monkeypatch.setattr(vcf_normalize, "_sample_names", lambda path: names[Path(path).name])
    inputs = VcfNormalizeRequest(inputs=[{"path": "/a", "role": r} for r in ("proband", "mother", "father")],
                                 work_dir="/w").inputs

    with pytest.raises(vcf_normalize.NormalizationError, match="2 samples where its inputs have 3"):
        vcf_normalize._sample_roles(inputs, [Path(f"norm{i}.vcf.gz") for i in range(3)],
                                    Path("merged.vcf.gz"))


class TestRequest:
    def test_a_merge_needs_a_role_for_every_input(self):
        with pytest.raises(ValueError, match="needs a role"):
            VcfNormalizeRequest(inputs=[{"path": "/a.vcf", "role": "proband"}, {"path": "/b.vcf"}],
                                work_dir="/w")

    def test_a_region_applies_only_to_a_merge(self):
        with pytest.raises(ValueError, match="only to a merge"):
            VcfNormalizeRequest(inputs=[{"path": "/a.vcf"}], work_dir="/w", region="chr1:1-10")

    def test_a_named_reference_needs_the_ref_check(self):
        with pytest.raises(ValueError, match="check_ref is false"):
            VcfNormalizeRequest(inputs=[{"path": "/a.vcf"}], work_dir="/w", reference="/r.fa",
                                check_ref=False)

    def test_a_role_cannot_name_another_directory(self):
        with pytest.raises(ValueError):
            VcfNormalizeRequest(inputs=[{"path": "/a.vcf", "role": "../x"}, {"path": "/b.vcf", "role": "m"}],
                                work_dir="/w")


def test_http_contract_requires_the_secret_and_reports_refusals(monkeypatch):
    from fastapi.testclient import TestClient
    import main
    from schemas import VcfNormalizeResult

    payload = {"inputs": [{"path": "/tmp/in.vcf"}], "work_dir": "/tmp/job_abc/norm", "reference": None}
    outcomes = iter([VcfNormalizeResult(success=True, manifest_path="/tmp/job_abc/norm/normalization.json"),
                     VcfNormalizeResult(success=False, error="bcftools failed (exit 255): mismatch")])
    monkeypatch.setattr(vcf_normalize, "run", lambda req: next(outcomes))
    headers = {"X-Bio-Service-Secret": settings.bio_service_secret}

    with TestClient(main.app) as client:
        assert client.post("/process/vcf-normalize", json=payload).status_code == 401
        done = client.post("/process/vcf-normalize", json=payload, headers=headers)
        refused = client.post("/process/vcf-normalize", json=payload, headers=headers)

    assert done.status_code == 200
    assert done.json()["manifest_path"].endswith("normalization.json")
    assert refused.status_code == 200
    assert refused.json() == {"success": False, "manifest_path": None,
                              "error": "bcftools failed (exit 255): mismatch"}


def test_http_reports_a_missing_tool_as_a_server_error(monkeypatch, tmp_path):
    from fastapi.testclient import TestClient
    import main

    # One record: a header-only file is refused (200) before any tool is needed.
    source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT",
                   "chr1\t1\t.\tA\tG")
    # A reference of its own: the endpoint refuses (200) before it reaches bcftools
    # when the host's default GRCh38 is missing, and this asks about the tool.
    reference = write(tmp_path / "ref.fa", ">chr1", "ACGT")
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    vcf_normalization.bcftools_version.cache_clear()
    try:
        with TestClient(main.app) as client:
            response = client.post("/process/vcf-normalize",
                                   json={"inputs": [{"path": str(source)}], "work_dir": str(tmp_path / "w"),
                                         "reference": str(reference)},
                                   headers={"X-Bio-Service-Secret": settings.bio_service_secret})
    finally:
        vcf_normalization.bcftools_version.cache_clear()

    assert response.status_code == 500
    assert "bcftools is not on the bioservice's PATH" in response.json()["detail"]


def test_eukaryote_normalization_refuses_a_bcftools_too_old_for_its_flags(monkeypatch, tmp_path):
    from pipelines.eukaryote_vcf import normalize_vcf

    monkeypatch.setattr(vcf_normalization, "bcftools_version", lambda: (1, 13))
    source = write(tmp_path / "in.vcf", "##fileformat=VCFv4.2", "##contig=<ID=I,length=300>",
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

    with pytest.raises(ValueError, match="too old to normalize"):
        normalize_vcf(source, tmp_path / "ref.fa", tmp_path / "out.vcf.gz", tmp_path)


@needs_bcftools
def test_a_record_left_aligned_past_its_neighbours_is_sorted_before_indexing(tmp_path):
    """A tandem duplication written at its 3' end left-aligns by its own length,
    past records between its two ends; the index refused the unsorted output."""
    unit = "ACGTTGCA"
    sequence = "G" * 10 + unit * 20 + "T" * 30
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\n" + sequence + "\n")
    try:
        subprocess.run(["samtools", "faidx", str(fasta)], check=False)
    except FileNotFoundError:
        pass  # no samtools on PATH: the index is written by hand below
    if not Path(f"{fasta}.fai").exists():
        Path(f"{fasta}.fai").write_text(f"chr1\t{len(sequence)}\t6\t{len(sequence)}\t{len(sequence) + 1}\n")
    end = 10 + len(unit) * 20
    snv = 40
    source = write(tmp_path / "in.vcf",
                   "##fileformat=VCFv4.2", f"##contig=<ID=chr1,length={len(sequence)}>",
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                   f"chr1\t{snv}\t.\t{sequence[snv - 1]}\t{'A' if sequence[snv - 1] != 'A' else 'C'}\t.\tPASS\t.",
                   f"chr1\t{end}\t.\t{sequence[end - 1]}\t{sequence[end - 1] + unit * 3}\t.\tPASS\t.")

    result, manifest = normalize(source, tmp_path / "work", reference=fasta)

    assert result.success, result.error
    positions = [int(line.split("\t")[1]) for line in records(manifest["normalized_path"])]
    assert positions == sorted(positions)
    assert positions[0] < snv

