"""The transfer-ladder report (benchmarks/ladder_report.py) on synthetic runs.
Software checks, not validation data."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

from benchmarks import ladder_report as lr

BIOSERVICE = Path(__file__).resolve().parents[1]


def test_isotonic_pools_violations_and_keeps_order():
    fit = lr.isotonic([(0.6, 0.5), (0.7, 0.8), (0.8, 0.6), (0.9, 0.9), (1.0, 0.95)])
    assert [x for x, _ in fit] == [0.6, 0.7, 0.8, 0.9, 1.0]
    assert [round(y, 3) for _, y in fit] == [0.5, 0.7, 0.7, 0.9, 0.95]
    assert all(a[1] <= b[1] for a, b in zip(fit, fit[1:]))


def test_crossing_interpolates_between_the_bracketing_pairs():
    fit = [(0.6, 0.4), (0.7, 0.6), (0.9, 0.95)]
    assert lr.crossing(fit, 0.5) == {"state": "crossed", "aai": pytest.approx(0.65), "bracket": [0.6, 0.7]}
    assert lr.crossing(fit, 0.9)["bracket"] == [0.7, 0.9]
    assert lr.crossing(fit, 0.3) == {"state": "holds_throughout", "aai": None, "bracket": [None, 0.6]}
    assert lr.crossing(fit, 0.99) == {"state": "never_reached", "aai": None, "bracket": [0.9, None]}
    assert lr.crossing([], 0.5)["state"] == "unmeasured"


def write_run(directory, manifest_sha, pairs, rows, harness="h" * 64, source="s" * 64):
    directory.mkdir(parents=True)
    (directory / "summary.json").write_text(json.dumps({
        "kind": "ladder", "status": "completed", "manifest_sha256": manifest_sha, "pairs": pairs, "transfer": rows,
        "date": "2026-11-12T00:00:00+00:00", "harness_sha256": harness, "code_sha256": {"ladder_report.py": harness},
        "source_sha256": source, "software_versions": {"x": "1"},
        "limitations": ["run note"]}))


def manifest(tmp_path):
    pairs = [{"ladder": "Q", "query": "Q", "reference": r, "left_out": level}
             for r, level in (("R1", "species"), ("R2", "genus"))]
    taxonomy = lambda species: {"species": species}
    data = {"title": "Ladders", "selection": "approved", "pairs": pairs, "limitations": ["manifest note"],
            "assemblies": [{"accession": a, "taxonomy": taxonomy(f"{a} sp."), "files": {"fasta": {"sha256": "0"}}}
                           for a in ("Q", "R1", "R2")]}
    path = tmp_path / "ladders.json"
    path.write_text(json.dumps(data))
    return path, pairs


def row(reference, method, aai, recall, status="completed"):
    return {"query": "Q", "reference": reference, "method": method, "status": status, "aai": aai,
            "coding_recall": recall, "ladder": "Q"}


def run_report(*args):
    return subprocess.run([sys.executable, str(BIOSERVICE / "benchmarks" / "ladder_report.py"), *map(str, args)],
                          capture_output=True, text=True, cwd=BIOSERVICE)


def test_report_combines_runs_and_states_failures(tmp_path):
    path, pairs = manifest(tmp_path)
    sha = lr.sha256_file(path)
    write_run(tmp_path / "a", sha, pairs[:1], [row("R1", "EUGLID", 0.95, 0.92), row("R1", "liftoff", 0.95, 0.9)])
    write_run(tmp_path / "b", sha, pairs[1:], [{**row("R2", "EUGLID", 0.7, 0.0, "refused"), "reason": "No assembly"},
                                                {**row("R2", "liftoff", 0.7, None, "failed"), "reason": "timed out"}])
    reply = run_report("--manifest", path, "--run", tmp_path / "a", "--run", tmp_path / "b", "--out", tmp_path / "out")
    assert reply.returncode == 0, reply.stderr
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["kind"] == "ladder" and summary["complete"] is True
    euglid, liftoff = summary["cutoffs"][0], summary["cutoffs"][1]
    assert euglid["thresholds"]["0.9"]["state"] == "crossed"
    assert liftoff["pairs_scored"] == 1 and liftoff["not_scored"] == ["Q <- R2: failed timed out"]
    assert [r["liftoff_status"] for r in summary["rungs"]] == ["completed", "failed"]
    # The refusal is scored as nothing recovered; the time-out is not scored.
    assert euglid["pairs_scored"] == 2 and euglid["refused"] == ["Q <- R2: No assembly"]
    assert [r["EUGLID_coding_recall"] for r in summary["rungs"]] == [0.92, 0.0]
    assert "Helixer was not run for this report." in summary["limitations"]
    for name, digest in summary["artifacts"].items():
        assert lr.sha256_file(tmp_path / "out" / name) == digest
    assert "<svg" in (tmp_path / "out" / "accuracy.svg").read_text()


def test_report_says_when_helixer_saw_the_queries_in_training(tmp_path):
    path, pairs = manifest(tmp_path)
    data = json.loads(path.read_text())
    data["assemblies"][0]["taxonomy"]["species"] = "Mus musculus"  # the query: a species Helixer trained on
    path.write_text(json.dumps(data))
    sha = lr.sha256_file(path)
    write_run(tmp_path / "a", sha, pairs, [row("R1", "EUGLID", 0.95, 0.92), row("R2", "EUGLID", 0.7, 0.5)])
    (tmp_path / "helixer").mkdir()
    (tmp_path / "helixer" / "helixer.json").write_text(json.dumps({
        "date": "2026-11-13T22:11:54Z", "provenance": {"image.txt": "helixer"},
        "rows": [{"query": "Q", "reference": None, "method": "Helixer", "status": "completed", "coding_recall": 0.8,
                  "ladder": "Q"}]}))
    reply = run_report("--manifest", path, "--run", tmp_path / "a", "--helixer", tmp_path / "helixer",
                       "--out", tmp_path / "out")
    assert reply.returncode == 0, reply.stderr
    summary = json.loads((tmp_path / "out" / "summary.json").read_text())
    assert summary["helixer"][0]["helixer_training_pool"] == "species"
    assert [line for line in summary["limitations"] if line.startswith(
        "Helixer's recall is not a held-out measurement: its authors trained or validated its released models on the "
        "species of 1 of the 1 Helixer queries here (0 of them the very assembly scored)")]
    assert "Helixer was not run for this report." not in summary["limitations"]


VALIDATOR = "Input validator reported {0} findings ({0} errors, 0 warnings); the tool continued with default non-strict validation."
ORGANELLAR = "{} parentless transcript rows holding exons or CDS (organellar genes written without a gene row) were read as the genes they name."
LEFT_OUT = "gff: 0 malformed lines, 3 exon/CDS rows and 0 transcripts without a parent were left out"


def test_report_states_each_annotation_and_tool_note_once(tmp_path):
    path, pairs = manifest(tmp_path)
    sha = lr.sha256_file(path)
    truth = {"truth_annotation_notes": [ORGANELLAR.format(3)]}
    first = [{**row("R1", "EUGLID", 0.95, 0.92), **truth, "reference_annotation_problems": [LEFT_OUT]},
             {**row("R1", "lifton", 0.95, 0.9), **truth, "reference_annotation_problems": [LEFT_OUT],
              "warnings": [VALIDATOR.format(100), ORGANELLAR.format(2)]}]
    second = [{**row("R2", "EUGLID", 0.7, 0.5), **truth},
              {**row("R2", "lifton", 0.7, 0.6), **truth, "warnings": [VALIDATOR.format(101)]}]
    write_run(tmp_path / "a", sha, pairs[:1], first)
    write_run(tmp_path / "b", sha, pairs[1:], second)
    # Runs measured before the report read notes from rows listed every
    # pair's tool warnings, and a note that applies only to held-out runs.
    for name, rows in (("a", first), ("b", second)):
        summary = json.loads((tmp_path / name / "summary.json").read_text())
        summary["limitations"] += ["Alignment-based truth is limited to sequence minimap2 asm20 aligns; taxa with no "
                                   "alignment are unscored."] + [f"lifton: {w}" for r in rows for w in r.get("warnings", [])]
        (tmp_path / name / "summary.json").write_text(json.dumps(summary))
    reply = run_report("--manifest", path, "--run", tmp_path / "a", "--run", tmp_path / "b", "--out", tmp_path / "out")
    assert reply.returncode == 0, reply.stderr
    limitations = json.loads((tmp_path / "out" / "summary.json").read_text())["limitations"]
    assert "LiftOn on 2 of 2 pairs: " + VALIDATOR.format("100–101") in limitations
    assert "LiftOn on 1 of 2 pairs: " + ORGANELLAR.format(2) in limitations
    assert limitations.count("Truth Q annotation: " + ORGANELLAR.format(3)) == 1
    assert limitations.count("Reference R1 annotation: " + LEFT_OUT) == 1
    assert not [line for line in limitations if line.startswith("lifton: ") or line.startswith("Alignment-based truth")]
    assert "manifest note" in limitations
    assert set(lr.LADDER_LIMITATIONS) <= set(limitations)


def test_report_refuses_gaps_overlaps_and_mixed_code(tmp_path):
    path, pairs = manifest(tmp_path)
    sha = lr.sha256_file(path)
    write_run(tmp_path / "a", sha, pairs[:1], [row("R1", "EUGLID", 0.95, 0.92)])
    reply = run_report("--manifest", path, "--run", tmp_path / "a", "--out", tmp_path / "o1")
    assert reply.returncode != 0 and "1 pairs are in no run" in reply.stderr
    assert run_report("--manifest", path, "--run", tmp_path / "a", "--out", tmp_path / "o2", "--allow-partial").returncode == 0
    assert json.loads((tmp_path / "o2" / "summary.json").read_text())["complete"] is False
    write_run(tmp_path / "b", sha, pairs, [row("R1", "EUGLID", 0.95, 0.92)])
    reply = run_report("--manifest", path, "--run", tmp_path / "a", "--run", tmp_path / "b", "--out", tmp_path / "o3")
    assert "also in a" in reply.stderr
    write_run(tmp_path / "c", sha, pairs[1:], [row("R2", "EUGLID", 0.7, 0.6)], harness="g" * 64)
    reply = run_report("--manifest", path, "--run", tmp_path / "a", "--run", tmp_path / "c", "--out", tmp_path / "o4")
    assert "different harness code" in reply.stderr
    write_run(tmp_path / "e", sha, pairs[1:], [row("R2", "EUGLID", 0.7, 0.6)], source="t" * 64)
    reply = run_report("--manifest", path, "--run", tmp_path / "a", "--run", tmp_path / "e", "--out", tmp_path / "o6")
    assert "different harness code" in reply.stderr
    write_run(tmp_path / "d", "0" * 64, pairs[1:], [])
    assert "different manifest" in run_report("--manifest", path, "--run", tmp_path / "d", "--out", tmp_path / "o5").stderr
