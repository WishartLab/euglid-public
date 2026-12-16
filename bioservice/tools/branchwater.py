"""Thin wrapper around sourmash_plugin_branchwater's ``fastgather`` and
``manysearch``.

The plugin needs a newer sourmash than the bioservice's env pins, so it lives
in its own conda env (``branchwater``), on the pipeline host only. Against the
143,384 GTDB RS226 species representatives fastgather took about 30 s on 16
threads and peaked near 4 GB; the stock ``sourmash gather`` took 9 min on one.
manysearch scores an upload against every reference genome
(tools/sourmash.py): with the signature check beside it, 19 s for the 1,347
references on 16 threads, where the batched ``sourmash search`` took 7 min on
one, with identical scores.

The database is the published zip of species-representative sketches (k=31,
scaled=1000, the parameters of the matching sketch, whose signature is reused)
and its lineage CSV. On the pipeline host they sit on local disk, because the
zip is read whole on every run and NFS would add about a minute.

``start`` launches a run in its own process group, so a comparison keeps
aligning while it works; ``collect`` waits for it and reads its CSV; ``stop``
ends it.
"""
from __future__ import annotations

import csv
import os
import re
import signal
import subprocess
from pathlib import Path

# Checked in order; BRANCHWATER_SOURMASH overrides all of them.
CANDIDATE_BINARIES = [
    "/apps/euglid/miniforge3/envs/branchwater/bin/sourmash",
    "/apps/euglid/miniconda3/envs/branchwater/bin/sourmash",
    "/home/ubuntu/miniconda3/envs/branchwater/bin/sourmash",
]
DATABASE_FILE = "gtdb-reps-rs226-k31.dna.zip"
TAXONOMY_FILE = "gtdb-rs226.lineages.csv"
# Local disk on the pipeline host first, then the shared data directory.
LOCAL_DATABASE_DIRS = ["/apps/euglid/data/sourmash"]
_PLUGIN_VERSION = re.compile(r"sourmash_plugin_branchwater (\S+?);")
_LOADED = re.compile(r"Loaded (\d+) search signature")
# manysearch exits 0 after leaving out references it cannot read or whose
# sketches do not match the query's; it says so only in these lines.
_LEFT_OUT = re.compile(r"WARNING: (?:skipped|could not load)[^\n]*")


def sourmash_binary() -> str | None:
    # os.path.isfile, not Path.is_file: another user's home is unreadable here.
    override = os.getenv("BRANCHWATER_SOURMASH")
    if override:
        return override if os.path.isfile(override) else None
    return next((path for path in CANDIDATE_BINARIES if os.path.isfile(path)), None)


def database_paths(data_dir) -> tuple[Path, Path] | None:
    """The sketch zip and its lineage CSV, or None when either is missing."""
    override = os.getenv("CONTAMINATION_DATABASE")
    if override:
        database = Path(override)
        taxonomy = Path(os.getenv("CONTAMINATION_TAXONOMY") or database.with_name(TAXONOMY_FILE))
        return (database, taxonomy) if database.is_file() and taxonomy.is_file() else None
    for directory in [*LOCAL_DATABASE_DIRS, Path(data_dir) / "derived" / "sourmash"]:
        database, taxonomy = Path(directory) / DATABASE_FILE, Path(directory) / TAXONOMY_FILE
        if os.path.isfile(database) and os.path.isfile(taxonomy):
            return database, taxonomy
    return None


def start(query_signature: Path, database: Path, out_csv: Path, *, log: Path, threads: int,
          threshold_bp: int, ksize: int, scaled: int, binary: str) -> subprocess.Popen:
    handle = Path(log).open("w")
    return subprocess.Popen(
        [binary, "scripts", "fastgather", str(query_signature), str(database), "-o", str(out_csv),
         "-t", str(threshold_bp), "-k", str(ksize), "-s", str(scaled), "-c", str(threads)],
        stdout=handle, stderr=subprocess.STDOUT, start_new_session=True)


def stop(process: subprocess.Popen) -> None:
    if process.poll() is None:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    process.wait()


def collect(process: subprocess.Popen, out_csv: Path, log: Path, timeout: float | None) -> list[dict]:
    """Wait up to ``timeout`` seconds (None: until it exits); the gather rows in rank order, or raise.
    No CSV after a clean exit means nothing passed the threshold."""
    try:
        code = process.wait(timeout=None if timeout is None else max(0, timeout))
    except subprocess.TimeoutExpired:
        stop(process)
        raise
    if code != 0:
        tail = Path(log).read_text(errors="replace")[-2000:] if Path(log).is_file() else ""
        raise RuntimeError(f"fastgather failed (rc={code}): {tail}")
    if not Path(out_csv).is_file():
        return []
    with Path(out_csv).open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    return sorted(rows, key=lambda row: int(row["gather_result_rank"]))


def manysearch(query_signature: Path, pathlist: Path, out_csv: Path, *, log: Path, threads: int,
               ksize: int, scaled: int, binary: str, moltype: str = "DNA") -> subprocess.Popen:
    """Start scoring the query against every signature listed in ``pathlist``,
    reporting every reference that shares a hash (threshold 0)."""
    with Path(log).open("w") as handle:
        return subprocess.Popen(
            [binary, "scripts", "manysearch", str(query_signature), str(pathlist), "-o", str(out_csv),
             "-k", str(ksize), "-s", str(scaled), "-m", moltype, "-t", "0", "-c", str(threads)],
            stdout=handle, stderr=subprocess.STDOUT, start_new_session=True)


def collect_manysearch(process: subprocess.Popen, out_csv: Path, log: Path, *, expected: int) -> list[dict]:
    """Wait for a manysearch run and return its rows, or raise unless it scored
    all ``expected`` references. An empty CSV means none shared a hash."""
    code = process.wait()
    text = Path(log).read_text(errors="replace") if Path(log).is_file() else ""
    if code != 0:
        raise RuntimeError(f"manysearch failed (rc={code}): {text[-2000:]}")
    left_out = _LEFT_OUT.findall(text)
    loaded = _LOADED.search(text)
    if left_out or not loaded or int(loaded.group(1)) != expected:
        found = loaded.group(1) if loaded else "no"
        raise RuntimeError(f"manysearch loaded {found} of {expected} references: {'; '.join(left_out)[:1000]}")
    if not Path(out_csv).is_file() or Path(out_csv).stat().st_size == 0:
        return []
    with Path(out_csv).open(newline="") as handle:
        return list(csv.DictReader(handle))


def run_details(log: Path) -> dict:
    """The plugin version and how many database sketches the run loaded."""
    text = Path(log).read_text(errors="replace") if Path(log).is_file() else ""
    version, loaded = _PLUGIN_VERSION.search(text), _LOADED.search(text)
    return {"version": version.group(1) if version else None,
            "database_signatures": int(loaded.group(1)) if loaded else None}
