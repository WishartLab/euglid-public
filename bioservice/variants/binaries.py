"""Finding tabix, bgzip and bcftools, wherever this host keeps them.

Every file-backed source shells out to htslib, and until now each resolved its
binary with `shutil.which("tabix") or "tabix"` — which works only if the process
happened to be started somewhere htslib is on PATH.

On the production host it is. On the dev host it is not: htslib lives in a conda
environment, and the service finds it only because systemd launches it through
`conda run -n euglid-dev`. Anything else — a rake task, a cron job, someone
debugging in a plain shell — gets `FileNotFoundError: 'tabix'` from inside a
worker thread, midway through a batch.

The deployment already records where htslib is, in `HTSLIB_BIN_DIR`. Nothing read
it. This does.

Resolution order, most specific first:

1. `TABIX_BIN` / `BGZIP_BIN` / `BCFTOOLS_BIN` — an explicit path for one binary
2. `HTSLIB_BIN_DIR` — the directory the deployment already sets
3. `PATH`
4. the bare name, so the error names the binary rather than a path we invented
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path


def resolve(name: str) -> str:
    explicit = os.environ.get(f"{name.upper()}_BIN")
    if explicit and _executable(explicit):
        return explicit

    directory = os.environ.get("HTSLIB_BIN_DIR")
    if directory:
        candidate = Path(directory) / name
        if _executable(candidate):
            return str(candidate)

    return shutil.which(name) or name


def available(name: str) -> tuple[bool, str]:
    """(usable, detail) for a source's own availability check.

    A missing binary is reported the same way a missing catalog is — up front,
    by name — rather than raised from a worker thread once the batch is running.
    The pipeline's whole unavailability contract rests on a source saying it
    cannot run *before* the caller records its fields as null.
    """
    path = resolve(name)
    if _executable(path) or shutil.which(path):
        return True, path

    hint = "set HTSLIB_BIN_DIR or put htslib on PATH"
    return False, f"{name} not found ({hint})"


def _executable(path) -> bool:
    candidate = Path(path)
    return candidate.is_file() and os.access(candidate, os.X_OK)
