"""Reading NCBI's assembly reports for other-eukaryote bundles (C6).

Datasets 18.33 prints `datasets summary genome` in snake_case while the data
package's own report stays camelCase; read as camelCase only, the summary had no
annotation release and every curated build failed before downloading.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.eukaryote_import import annotation_identity, one_report  # noqa: E402

SNAKE = {"accession": "GCF_000002945.2", "paired_accession": "GCA_000002945.3",
         "organism": {"organism_name": "Schizosaccharomyces pombe", "tax_id": 4896},
         "annotation_info": {"provider": "PomBase", "name": "Annotation submitted by PomBase",
                             "release_date": "2022-07-14",
                             "stats": {"gene_counts": {"protein_coding": 5122}}}}
CAMEL = {"accession": "GCF_000002945.2", "pairedAccession": "GCA_000002945.2",
         "organism": {"organismName": "Schizosaccharomyces pombe", "taxId": 4896},
         "annotationInfo": {"provider": "PomBase", "name": "Annotation submitted by PomBase",
                            "releaseDate": "2022-07-14"}}


def write_report(tmp_path, *rows):
    path = tmp_path / "assembly.jsonl"
    path.write_text("".join(json.dumps(row) + "\n" for row in rows))
    return path


@pytest.mark.parametrize("row", [SNAKE, CAMEL], ids=["summary (snake_case)", "package (camelCase)"])
def test_either_spelling_of_the_report_reads_the_same(tmp_path, row):
    report = one_report(write_report(tmp_path, row), "GCF_000002945.2")

    assert annotation_identity(report) == ("PomBase", "Annotation submitted by PomBase (2022-07-14)")
    assert report["organism"]["taxId"] == 4896
    assert report["organism"]["organismName"] == "Schizosaccharomyces pombe"
    assert report["pairedAccession"].startswith("GCA_000002945.")


def test_nested_keys_are_converted_too(tmp_path):
    report = one_report(write_report(tmp_path, SNAKE), "GCF_000002945.2")

    assert report["annotationInfo"]["stats"]["geneCounts"]["proteinCoding"] == 5122


def test_another_assembly_in_the_report_is_still_refused(tmp_path):
    other = {**SNAKE, "accession": "GCF_000002945.1"}

    with pytest.raises(ValueError, match="exactly one report"):
        one_report(write_report(tmp_path, other), "GCF_000002945.2")


def test_a_report_without_an_annotation_release_is_still_refused(tmp_path):
    bare = {key: value for key, value in SNAKE.items() if key != "annotation_info"}

    with pytest.raises(ValueError, match="no identifiable annotation release"):
        annotation_identity(one_report(write_report(tmp_path, bare), "GCF_000002945.2"))


def test_a_failed_import_keeps_its_logs_and_drops_the_package(tmp_path, monkeypatch):
    import variants.eukaryote_import as importer
    from config import settings
    from schemas import VariantReferenceImportRequest

    monkeypatch.setattr(settings, "data_dir", str(tmp_path))
    monkeypatch.setattr(importer.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(importer, "java", lambda tool: ["java"])
    monkeypatch.setattr(importer, "taxonomy_report", lambda taxonomy_id, work: {"genetic_code": {"primary": {"id": 1}}})
    monkeypatch.setattr(importer, "code_names", lambda codes, custom: {1: "Standard"})

    def run_tool(args, work, name, output=None):
        (work / f"{name}.log").write_text("")
        if name == "assembly":
            (work / "assembly.stdout").write_text(json.dumps(SNAKE) + "\n")
        else:
            Path(args[args.index("--filename") + 1]).write_bytes(b"not a zip")
        return {}

    monkeypatch.setattr(importer, "run_tool", run_tool)

    with pytest.raises(Exception):
        importer.import_reference(VariantReferenceImportRequest(bundle_id=7, assembly_accession="GCF_000002945.2"))

    [work] = (tmp_path / "variant_references" / "inputs").glob(".import_7_*")
    assert sorted(path.name for path in work.iterdir()) == ["assembly.log", "assembly.stdout", "download.log"]
    assert not (tmp_path / "variant_references" / "inputs" / "import_7").exists()


def test_an_eva_catalogue_that_cannot_be_attached_says_why(tmp_path, monkeypatch):
    import variants.eva_catalog as eva
    from variants.eukaryote_import import eva_source

    unpaired = {"accession": "GCF_000002945.2", "organism": {"taxId": 4896}}
    assert eva_source(unpaired, {}, tmp_path) == (
        None, "not attached: NCBI pairs no GenBank assembly with GCF_000002945.2")

    def no_release(gca, release=None, opener=None, taxonomy_id=None):
        assert taxonomy_id == 4896
        raise LookupError(f"EVA release 9 has no release for {gca}")

    monkeypatch.setattr(eva, "release_url", no_release)
    paired = {**unpaired, "pairedAccession": "GCA_000002945.2"}
    assert eva_source(paired, {}, tmp_path) == (
        None, "not attached: EVA release 9 has no release for GCA_000002945.2")
    assert not (tmp_path / "eva").exists()


@pytest.mark.parametrize("named", [True, False])
def test_eva_for_another_version_of_the_assembly_uses_only_shared_sequences(tmp_path, monkeypatch, named):
    # Fission yeast: EVA has GCA_000002945.2, NCBI pairs the bundle with .3. Both
    # have chromosome I as CU329670.1; their mitochondria differ (X54421.1 against
    # MK618072.1) though both are called MT, and so differ in every position.
    import gzip
    import shutil

    import pysam

    import variants.eva_catalog as eva
    import variants.eukaryote_import as importer
    from variants.eukaryote_import import eva_source

    if not named:
        # Past SHARED_NAMED the shared sequences are counted, not listed (goat: 8,340).
        monkeypatch.setattr(importer, "SHARED_NAMED", 0)
    fasta = tmp_path / "genomic.fna"
    fasta.write_text(">NC_003424.3\nACGTACGT\n>NC_088682.1\nACGTACGT\n")
    pysam.faidx(str(fasta))
    sequence_report = tmp_path / "sequence_report.jsonl"
    sequence_report.write_text("".join(json.dumps(row) + "\n" for row in (
        {"refseqAccession": "NC_003424.3", "genbankAccession": "CU329670.1", "sequenceName": "I",
         "chrName": "I", "length": 8},
        {"refseqAccession": "NC_088682.1", "genbankAccession": "MK618072.1", "sequenceName": "MT",
         "chrName": "MT", "length": 8})))
    source = tmp_path / "source.vcf.gz"
    with gzip.open(source, "wt") as out:
        out.write('##fileformat=VCFv4.2\n##contig=<ID=I,accession="CU329670.1">\n'
                  '##contig=<ID=MT,accession="X54421.1">\n##contig=<ID=AB325691.1,accession="AB325691.1">\n'
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                  "I\t2\trs1\tC\tT\t.\t.\tSID=PRJEB1\n"
                  "MT\t2\trs2\tC\tT\t.\t.\tSID=PRJEB1\n"
                  "AB325691.1\t2\trs3\tC\tT\t.\t.\tSID=PRJEB1\n")
    url = "https://eva.test/4896_GCA_000002945.2_current_ids.vcf.gz"
    monkeypatch.setattr(eva, "find_release", lambda gca, taxonomy_id=None: (url, None, "GCA_000002945.2"))
    monkeypatch.setattr(eva, "download", lambda url, md5, destination: shutil.copy(source, destination) and destination)

    report = {"accession": "GCF_000002945.2", "pairedAccession": "GCA_000002945.3", "organism": {"taxId": 4896}}
    catalogue, note = eva_source(report, {"fasta": fasta, "sequence_report": sequence_report}, tmp_path)

    records = [line for line in catalogue["file"].read_text().splitlines() if not line.startswith("#")]
    assert records == ["NC_003424.3\t2\t.\tC\tT\t.\t.\tRS=rs1;SID=PRJEB1"]
    assert catalogue["version"] == "EVA release 9, GCA_000002945.2"
    listed = ": CU329670.1" if named else ""
    assert note == ("attached: EVA release 9, GCA_000002945.2 (no release for the paired GCA_000002945.3; "
                    f"1 shared sequence{listed}), 1 variants")
    assert ("matched by accession (CU329670.1)" if named else "matched by accession (1 sequence)") in catalogue["description"]
    assert "left out 2 on a sequence GCA_000002945.3 does not share" in catalogue["description"]
