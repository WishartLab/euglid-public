"""The chromosome step's worker pool must not fork the bioservice.

Concurrent reference builds share one uvicorn process, each on its own thread.
A forked worker keeps every lock exactly as it stood at the fork, so a lock
another thread holds at that instant stays held in the child forever. On
2026-10-07 that hung ten builds on the pipeline host at "Processing chromosome
data": the workers sat on a futex with no CPU used until the caller's six-hour
timeout.

The test sets up the same conditions. Another thread holds a lock while the
pool starts, and the worker's first `print` would take that lock. A forked
worker inherits the held lock and hangs. A spawned worker imports the module
afresh and never sees it.
"""
from __future__ import annotations

import os
import threading
from pathlib import Path

from services import DatasetService

ACCESSION = "GCF_000000001.1"
CHROMOSOMES = [("1", "NC_000001.1", "ACGT" * 500), ("2", "NC_000002.1", "GGCA" * 500)]


def _write_chromosomes(work_dir: Path) -> None:
    data_dir = work_dir / "ncbi_dataset" / "data" / ACCESSION
    data_dir.mkdir(parents=True)
    for name, accession, seq in CHROMOSOMES:
        (data_dir / f"chr{name}.fna").write_text(f">{accession} chromosome {name}\n{seq}\n")


def test_workers_do_not_inherit_a_lock_held_by_another_thread(tmp_path, monkeypatch):
    _write_chromosomes(tmp_path)
    monkeypatch.setenv("CHROMOSOME_WORKERS", "2")
    monkeypatch.setattr(DatasetService, "fetch_sequence_report", lambda _acc: [
        {"role": "assembled-molecule", "chr_name": name, "refseq_accession": acc, "length": len(seq)}
        for name, acc, seq in CHROMOSOMES
    ])
    monkeypatch.setattr(DatasetService, "fetchGCContent", lambda _acc: 50.0)

    held = threading.Lock()
    parent = os.getpid()

    # Shadows the builtin for this module only. The parent prints normally;
    # a worker that shares this module's memory waits on `held` first.
    def print_after_lock(*args, **kwargs):
        if os.getpid() != parent:
            with held:
                pass
        print(*args, **kwargs)

    monkeypatch.setattr(DatasetService, "print", print_after_lock, raising=False)

    outcome = {}
    cgview = {"cgview": {"sequence": {"contigs": []}}}

    def build():
        outcome["result"] = DatasetService.getChromosomeData(ACCESSION, cgview, work_dir=str(tmp_path))

    held.acquire()
    try:
        runner = threading.Thread(target=build, daemon=True)
        runner.start()
        runner.join(timeout=60)
    finally:
        held.release()

    assert not runner.is_alive(), "chromosome workers hung on a lock copied from the parent"
    chromosomes, _ = outcome["result"]
    assert [c["chr_accession"] for c in chromosomes] == ["NC_000001.1", "NC_000002.1"]
    assert [c["sequence_length"] for c in chromosomes] == [2000, 2000]
