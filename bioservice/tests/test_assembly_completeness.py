"""Completeness beside the alignment, read against the reference's own score.

A stand-in compleasm (tests/fake_compleasm.py) writes the files the real one
does, so the start, collect, timeout and caching paths run without the tool or
its lineage data.
"""
import json
import time

import pytest

from services.assembly_completeness import COMPLETENESS_POLICY, CompletenessRun, choose_lineage
from tests.fake_compleasm import SUMMARY
from tools import compleasm


@pytest.fixture
def tool(tmp_path, fake_compleasm):
    upload, reference = tmp_path / "upload.fa", tmp_path / "ref.fa"
    upload.write_text(">u\nACGT\n")
    reference.write_text(">r\nACGT\n")
    out = tmp_path / "out"
    out.mkdir()
    return {"upload": upload, "reference": reference, "out": out, "work": tmp_path / "work", "data": tmp_path,
            "binary": fake_compleasm["binary"]}


def test_summary_parses_every_category_and_counts_complete(tmp_path):
    path = tmp_path / "summary.txt"
    path.write_text(SUMMARY)
    score = compleasm.parse_summary(path)
    assert score["lineage"] == "eukaryota_odb12" and score["markers"] == 129
    assert score["single_copy"] == {"percent": 84.5, "count": 109}
    assert score["complete"] == {"percent": 85.27, "count": 110}
    path.write_text("## lineage: eukaryota_odb12\nS:84.50%, 109\n")
    with pytest.raises(ValueError, match="Unreadable"):
        compleasm.parse_summary(path)


def test_the_dataset_and_its_release_come_from_the_download(tmp_path):
    from tests.fake_compleasm import install
    _, library = install(tmp_path)
    assert compleasm.lineage_dataset(library, "eukaryota") == {"name": "eukaryota_odb12", "release": "2026-05-22"}
    assert compleasm.lineage_dataset(library, "fungi") is None
    (library / "eukaryota_odb12.tmp").touch()
    assert compleasm.lineage_dataset(library, "eukaryota") is None


def test_upload_and_reference_are_scored_and_the_reference_kept(tool):
    run = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"], tool["data"])
    section = run.collect(30, tool["reference"], tool["out"])
    assert section["status"] == "completed" and section["version"] == "0.2.9"
    assert section["dataset"] == {"name": "eukaryota_odb12", "release": "2026-05-22"}
    assert section["upload"]["complete"]["percent"] == 85.27
    assert section["reference"]["complete"]["percent"] == 86.82
    assert section["reference_kept"] is False
    assert (tool["out"] / "busco_full_table.tsv").read_text().startswith("# Busco id")
    kept = json.loads((tool["data"] / "ref.fa.completeness.eukaryota_odb12.json").read_text())
    assert kept["score"]["markers"] == 129
    # The next comparison against the reference runs only the upload.
    again = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"] / "2", tool["data"])
    assert list(again.processes) == ["upload"]
    section = again.collect(30, tool["reference"], tool["out"])
    assert section["reference_kept"] is True and section["reference"]["complete"]["count"] == 112


def test_a_changed_reference_is_scored_again(tool):
    CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"], tool["data"]).collect(
        30, tool["reference"], tool["out"])
    tool["reference"].write_text(">r\nACGTACGT\n")
    run = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"] / "2", tool["data"])
    assert set(run.processes) == {"upload", "reference"}
    run.stop()


def test_an_overrun_is_recorded_and_its_processes_ended(tool, monkeypatch):
    monkeypatch.setenv("FAKE_COMPLEASM_SLEEP", "30")
    run = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"], tool["data"])
    started = time.monotonic()
    section = run.collect(0.5, tool["reference"], tool["out"])
    assert time.monotonic() - started < 10
    assert section["status"] == "timed_out" and section["upload"] is None
    assert all(process.poll() is not None for process, _ in run.processes.values())


def test_without_a_timeout_it_waits_for_compleasm_to_finish(tool, monkeypatch):
    monkeypatch.setenv("FAKE_COMPLEASM_SLEEP", "2")
    run = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"], tool["data"])
    section = run.collect(None, tool["reference"], tool["out"])
    assert section["status"] == "completed" and section["upload"]["complete"]["count"] == 110


def test_a_failure_is_recorded_not_raised(tool, monkeypatch):
    monkeypatch.setenv("FAKE_COMPLEASM_FAIL", "1")
    section = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"], tool["data"]).collect(
        30, tool["reference"], tool["out"])
    assert section["status"] == "failed" and "simulated failure" in section["reason"]
    assert section["failed_side"] == "upload"
    assert (tool["out"] / section["diagnostic_log"]).read_text().endswith("simulated failure\n")


def test_plant_upload_and_reference_do_not_race_on_library_metadata(tmp_path, monkeypatch):
    from tests.fake_compleasm import install
    binary, library = install(tmp_path / "tool", lineages=("eukaryota", "embryophyta"))
    monkeypatch.setenv("COMPLEASM_PATH", str(binary))
    monkeypatch.setenv("COMPLEASM_LIBRARY", str(library))
    monkeypatch.setenv("FAKE_COMPLEASM_LIBRARY_RACE", "1")
    monkeypatch.setitem(COMPLETENESS_POLICY, "lineage", None)
    upload, reference, out = tmp_path / "upload.fa", tmp_path / "ref.fa", tmp_path / "out"
    upload.write_text(">u\nACGT\n"); reference.write_text(">r\nACGT\n"); out.mkdir()
    run = CompletenessRun.begin(upload, reference, tmp_path / "work", tmp_path,
                               taxonomy={"kingdom": "Viridiplantae", "phylum": "Streptophyta"})
    section = run.collect(30, reference, out)
    assert section["status"] == "completed" and section["dataset"]["name"] == "embryophyta_odb12"
    assert not (library / "file_versions.tsv.tmp").exists()


def test_without_the_tool_or_its_dataset_completeness_is_unavailable(tool, monkeypatch):
    monkeypatch.setenv("COMPLEASM_PATH", str(tool["data"] / "missing"))
    section = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"], tool["data"]).collect(
        30, tool["reference"], tool["out"])
    assert section["status"] == "unavailable" and "not installed" in section["reason"]
    monkeypatch.setenv("COMPLEASM_PATH", str(tool["binary"]))
    monkeypatch.setenv("COMPLEASM_LIBRARY", str(tool["data"] / "empty"))
    section = CompletenessRun.begin(tool["upload"], tool["reference"], tool["work"], tool["data"]).collect(
        30, tool["reference"], tool["out"])
    assert section["status"] == "unavailable" and "eukaryota lineage dataset" in section["reason"]


@pytest.mark.parametrize("taxonomy,lineage", [
    ({"kingdom": "Metazoa", "phylum": "Chordata", "class_name": "Mammalia"}, "metazoa"),
    ({"kingdom": None, "phylum": "Metazoa", "class_name": "Arthropoda"}, "metazoa"),  # shifted NCBI ranks
    ({"kingdom": "Fungi", "phylum": "Ascomycota"}, "fungi"),
    ({"kingdom": "Viridiplantae", "phylum": "Streptophyta", "class_name": "Magnoliopsida"}, "embryophyta"),
    ({"kingdom": "Viridiplantae", "phylum": "Streptophyta", "class_name": "Zygnemophyceae"}, "eukaryota"),
    ({"kingdom": "Viridiplantae", "phylum": "Chlorophyta"}, "eukaryota"),
    ({}, "eukaryota"),
    (None, "eukaryota"),
])
def test_the_marker_set_follows_the_reference_kingdom(taxonomy, lineage):
    chosen, basis = choose_lineage(taxonomy, {**COMPLETENESS_POLICY, "lineage": None})
    assert chosen == lineage and basis.endswith(".")
    assert choose_lineage(taxonomy, {**COMPLETENESS_POLICY, "lineage": "primates"})[0] == "primates"


def test_a_kingdom_set_is_used_when_downloaded_and_eukaryota_otherwise(tmp_path, monkeypatch):
    from tests.fake_compleasm import install
    binary, library = install(tmp_path / "tool", lineages=("eukaryota", "metazoa"))
    monkeypatch.setenv("COMPLEASM_PATH", str(binary))
    monkeypatch.setenv("COMPLEASM_LIBRARY", str(library))
    monkeypatch.setitem(COMPLETENESS_POLICY, "lineage", None)
    upload, reference = tmp_path / "upload.fa", tmp_path / "ref.fa"
    upload.write_text(">u\nACGT\n")
    reference.write_text(">r\nACGT\n")
    (tmp_path / "out").mkdir()
    animal = CompletenessRun.begin(upload, reference, tmp_path / "w1", tmp_path, taxonomy={"kingdom": "Metazoa"})
    section = animal.collect(30, reference, tmp_path / "out")
    assert section["status"] == "completed" and section["lineage"] == "metazoa"
    assert section["dataset"]["name"] == "metazoa_odb12" and section["upload"]["lineage"] == "metazoa_odb12"
    assert section["lineage_basis"] == "Chosen from the reference's kingdom (Metazoa)."
    assert (tmp_path / "ref.fa.completeness.metazoa_odb12.json").is_file()  # kept per marker set
    plant = CompletenessRun.begin(upload, reference, tmp_path / "w2", tmp_path,
                                  taxonomy={"kingdom": "Viridiplantae", "phylum": "Streptophyta"})
    section = plant.collect(30, reference, tmp_path / "out")
    assert section["lineage"] == "eukaryota" and section["dataset"]["name"] == "eukaryota_odb12"
    assert section["lineage_basis"] == "The embryophyta marker set is not downloaded, so the eukaryote set is used."
