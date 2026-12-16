"""Thin wrapper around compleasm, BUSCO-style completeness from miniprot and hmmer.

compleasm lives in its own conda env (it pins Python 3.9), on the pipeline host
only; a mammalian run needs miniprot's ~28 GB. It looks for miniprot and
hmmsearch on PATH, so ``start`` puts that env's bin first. Lineage datasets are
downloaded once with ``compleasm download --odb odb12 -L <library> <lineage>...``
(DEPLOYMENT.md, "Pipeline host").

``start`` launches a run in its own process group, so a comparison can keep
aligning while it works and ``stop`` can end the whole tree; ``collect`` waits
for it and parses ``summary.txt``.
"""
from __future__ import annotations

import os
import re
import shutil
import signal
import subprocess
from pathlib import Path

# Checked in order; COMPLEASM_PATH overrides all of them.
CANDIDATE_BINARIES = [
    "/apps/euglid/miniforge3/envs/compleasm/bin/compleasm",
    "/apps/euglid/miniconda3/envs/compleasm/bin/compleasm",
    "/home/ubuntu/miniconda3/envs/compleasm/bin/compleasm",
]
CATEGORIES = {"S": "single_copy", "D": "duplicated", "F": "fragmented", "I": "interspaced", "M": "missing"}
_SUMMARY_LINE = re.compile(r"^([SDFIM]):([\d.]+)%,\s*(\d+)$")


def compleasm_binary() -> str | None:
    # os.path.isfile, not Path.is_file: another user's home (the dev
    # candidate) is unreadable here, and Path.is_file raises on that.
    override = os.getenv("COMPLEASM_PATH")
    if override:
        return override if os.path.isfile(override) else None
    for path in CANDIDATE_BINARIES:
        if os.path.isfile(path):
            return path
    return shutil.which("compleasm")


def library_path(data_dir) -> Path:
    return Path(os.getenv("COMPLEASM_LIBRARY") or Path(data_dir) / "derived" / "busco_downloads")


def lineage_dataset(library: Path, lineage: str) -> dict | None:
    """The downloaded dataset for ``lineage``: its directory name and release
    date (from the archive compleasm downloaded), or None when absent."""
    library = Path(library)
    datasets = sorted(p for p in library.glob(f"{lineage}_odb*") if p.is_dir()
                      and library.joinpath(p.name + ".done").is_file()
                      and not library.joinpath(p.name + ".tmp").exists()
                      and (p.joinpath("refseq_db.faa").is_file() or p.joinpath("refseq_db.faa.gz").is_file())
                      and p.joinpath("hmms").is_dir() and p.joinpath("scores_cutoff").is_file())
    if not datasets:
        return None
    name = datasets[-1].name
    archives = sorted(library.glob(f"{name}.*.tar.gz"))
    release = archives[-1].name[len(name) + 1:-len(".tar.gz")] if archives else None
    return {"name": name, "release": release}


def isolated_library(library: Path, destination: Path) -> Path:
    """compleasm refreshes downloader metadata even with downloaded datasets.
    Its .tmp markers are not concurrency-safe. Each process gets its own
    metadata, sharing completed dataset directories by symlink."""
    destination.mkdir(parents=True, exist_ok=True)
    for path in Path(library).iterdir():
        if path.name.endswith(".tmp"):
            continue
        target = destination / path.name
        if path.is_dir():
            # Never expose an incomplete download through a writable symlink.
            # The downloader must create missing datasets inside this run.
            if library.joinpath(path.name + ".done").is_file() and not library.joinpath(path.name + ".tmp").exists():
                target.symlink_to(path.resolve(), target_is_directory=True)
        elif path.is_file() and not path.name.endswith(".tar.gz"):
            shutil.copyfile(path, target)
    return destination


def start(fasta: Path, out_dir: Path, *, lineage: str, library: Path, threads: int, binary: str,
          dataset_name: str | None = None) -> subprocess.Popen:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    local_library = isolated_library(library, out_dir / "library")
    odb = (dataset_name or f"{lineage}_odb12").rsplit("_", 1)[1]
    # compleasm looks for miniprot and hmmsearch beside its module, in the
    # working directory and then on PATH. The bioservice's env has no hmmsearch,
    # so compleasm's own env goes first, as when it was installed and measured.
    path = os.pathsep.join(filter(None, [str(Path(binary).parent), os.environ.get("PATH")]))
    with (out_dir / "compleasm.log").open("w") as log:
        return subprocess.Popen(
            [binary, "run", "-a", str(fasta), "-o", str(out_dir), "-l", lineage, "--odb", odb,
             "-L", str(local_library), "-t", str(threads)],
            stdout=log, stderr=subprocess.STDOUT, start_new_session=True, env={**os.environ, "PATH": path})


def stop(process: subprocess.Popen) -> None:
    """End a run and everything it started (miniprot, hmmsearch)."""
    if process.poll() is None:
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    process.wait()


def parse_summary(path: Path) -> dict:
    """compleasm's summary.txt: the lineage, then S/D/F/I/M as percent and
    count, and N, the number of marker genes."""
    result = {"lineage": None, "markers": None}
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith("## lineage:"):
            result["lineage"] = line.split(":", 1)[1].strip()
        elif line.startswith("N:"):
            result["markers"] = int(line[2:])
        elif match := _SUMMARY_LINE.match(line):
            key = CATEGORIES[match[1]]
            result[key] = {"percent": float(match[2]), "count": int(match[3])}
    if result["markers"] is None or any(key not in result for key in CATEGORIES.values()):
        raise ValueError(f"Unreadable compleasm summary: {path}")
    complete = result["single_copy"]["count"] + result["duplicated"]["count"]
    result["complete"] = {"percent": round(100 * complete / result["markers"], 2), "count": complete}
    return result


def collect(process: subprocess.Popen, out_dir: Path, timeout: float | None) -> dict:
    """Wait up to ``timeout`` seconds (None: until it exits); the parsed summary, or raise."""
    try:
        code = process.wait(timeout=None if timeout is None else max(0, timeout))
    except subprocess.TimeoutExpired:
        stop(process)
        raise
    if code != 0:
        log = Path(out_dir) / "compleasm.log"
        tail = log_tail(log)
        raise RuntimeError(f"compleasm failed (rc={code}): {tail}")
    return parse_summary(Path(out_dir) / "summary.txt")


def log_tail(path: Path, limit: int = 2000) -> str:
    if not path.is_file():
        return ""
    with path.open("rb") as handle:
        handle.seek(0, os.SEEK_END)
        handle.seek(max(0, handle.tell() - limit))
        return handle.read(limit).decode("utf-8", errors="replace")
