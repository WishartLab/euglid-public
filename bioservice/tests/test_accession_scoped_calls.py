"""`--reference` must never ride along on an accession-scoped `datasets` call.

This exists because of a real failure. `rake genomes:assembly_metadata` on
production left five complete genomes unnamed — dingo GCF_003254725.2,
Spodoptera litura, Bos indicus x taurus, Plectropomus leopardus, Leopardus
geoffroyi — reporting only:

    Error: No accessions match current filters

They are perfectly ordinary chromosome-level RefSeq assemblies. The filter that
matched nothing was `--reference`, which limits results to the assembly NCBI has
designated its species' reference. An accession already names one assembly
exactly, so on an accession-scoped call the flag can only ever subtract, and it
does so silently: an empty package, not an error. Measured against the live API
with `datasets download ... --preview`:

    GCF_000146045.2 (yeast, a designated reference)  --reference: record_count=1
    GCF_000146045.2                                  no flag:     record_count=1
    GCF_003254725.2 (dingo, not a reference)         --reference: record_count=0
    GCF_003254725.2                                  no flag:     record_count=1

So it is a no-op at best and data loss at worst. It stays on the taxon queries in
scripts/update_reference_accessions.py, which is where it means something.
"""
from __future__ import annotations

import ast
import subprocess
import sys
from pathlib import Path

import pytest

MODULE_PATH = Path(__file__).resolve().parents[1] / "tools" / "NCBIDatasets.py"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import NCBIDatasets  # noqa: E402


def _accession_scoped_nodes(tree):
    """Every `datasets ... accession ...` command built in the module: list
    literals that name the `accession` subcommand, plus calls to the shared
    summary command builder."""
    found = []
    for node in ast.walk(tree):
        if isinstance(node, ast.List):
            strings = [e.value for e in node.elts if isinstance(e, ast.Constant) and isinstance(e.value, str)]
            if "datasets" in strings and "accession" in strings:
                found.append((node.lineno, strings))
        elif isinstance(node, ast.Call):
            name = getattr(node.func, "id", None) or getattr(node.func, "attr", None)
            if name == "_summary_base_cmd":
                strings = [a.value for a in node.args if isinstance(a, ast.Constant) and isinstance(a.value, str)]
                found.append((node.lineno, strings))
    return found


def test_no_accession_scoped_call_passes_the_reference_flag():
    tree = ast.parse(MODULE_PATH.read_text(encoding="utf-8"))
    nodes = _accession_scoped_nodes(tree)
    # Guard the guard: if the module is refactored so nothing matches, this test
    # would pass vacuously.
    assert len(nodes) >= 4, f"expected the accession-scoped commands, found {nodes}"

    offenders = [(lineno, strings) for lineno, strings in nodes if "--reference" in strings]
    assert offenders == [], (
        "--reference on an accession-scoped datasets call empties the result for "
        f"any non-reference assembly; found at line(s) {[l for l, _ in offenders]}"
    )


def test_the_sequence_report_asks_for_the_accession_it_was_given(monkeypatch):
    captured = []

    def fake_run(cmd, **_kwargs):
        captured.append(list(cmd))
        return subprocess.CompletedProcess(
            args=cmd, returncode=0,
            stdout='{"reports": [{"refseq_accession": "NC_1.1", "chr_name": "1", "role": "assembled-molecule"}]}',
            stderr="",
        )

    monkeypatch.setattr(NCBIDatasets.subprocess, "run", fake_run)
    NCBIDatasets.fetch_sequence_report.cache_clear()

    rows = NCBIDatasets.fetch_sequence_report("GCF_003254725.2")

    assert rows == [{"refseq_accession": "NC_1.1", "chr_name": "1", "role": "assembled-molecule"}]
    cmd = captured[0]
    assert cmd[:5] == ["datasets", "summary", "genome", "accession", "GCF_003254725.2"]
    assert "--report" in cmd and "sequence" in cmd
    assert "--reference" not in cmd
    NCBIDatasets.fetch_sequence_report.cache_clear()


@pytest.mark.parametrize("builder", ["downloadGenomeDataset", "_downloadWholeGenomeFasta", "downloadReferenceFasta", "downloadGff3Only"])
def test_downloads_name_the_accession_without_filtering_it_away(monkeypatch, tmp_path, builder):
    captured = []

    def fake_retries(cmd, **_kwargs):
        captured.append(list(cmd))
        raise RuntimeError("stop after the command is built")

    monkeypatch.setattr(NCBIDatasets, "_run_with_retries", fake_retries)
    monkeypatch.setattr(NCBIDatasets, "fetchAssembledChromosomes", lambda *a, **k: ["1", "2"])

    with pytest.raises(Exception):
        getattr(NCBIDatasets, builder)("GCF_003254725.2", str(tmp_path))

    assert captured, "the download never reached the datasets command"
    cmd = captured[0]
    assert cmd[:5] == ["datasets", "download", "genome", "accession", "GCF_003254725.2"]
    assert "--reference" not in cmd
