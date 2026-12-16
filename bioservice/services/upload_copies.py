"""Copies of uploads on this host's own disk, for uploads that live on a network share.

On the pipeline host the uploads directory is the production host's data
volume, mounted over NFS through WireGuard (about 45–55 MB/s). Matching reads an
upload over it once. The comparison reads it again, often after other
comparisons have pushed it out of memory, and with miniprot, compleasm and the
contamination screen reading it at the same moment. Cutting a 1 GB upload into
alignment windows, which minimap2 waits for, took 23 s over the share and 11.6 s
from this host's disk (23 October 2026).

So once the matching scan has read the upload, while it is still in memory, a
background thread copies it here (about 1.4 s per GB), and the comparison reads
that copy while it still matches the original. Each copy is a directory under
WORK_DIR/upload-copies named by the job id, holding the upload under its own
name and, written last, source.json: the original's path, size and mtime.
sweep() removes copies whose original is gone or changed (Rails removes the
upload once the comparison is done, cancelled or expired), unfinished ones, and
any older than MAX_AGE_SECONDS.
"""
from __future__ import annotations

import json
import logging
import re
import shutil
import threading
import time
from pathlib import Path

from config import settings

logger = logging.getLogger(__name__)

NETWORK_FILESYSTEMS = frozenset({"nfs", "nfs4", "cifs", "smb3", "fuse.sshfs", "9p"})
MAX_AGE_SECONDS = 3 * 86400
# A copy without source.json this old was cut short (a restart while copying).
UNFINISHED_SECONDS = 3600
_JOB_ID = re.compile(r"^[A-Za-z0-9_][A-Za-z0-9_.-]{0,127}$")


def copies_dir() -> Path:
    return Path(settings.work_dir) / "upload-copies"


def _directory(job_id: str) -> Path:
    if not _JOB_ID.match(job_id or ""):
        raise ValueError(f"Invalid job id {job_id!r}")
    return copies_dir() / job_id


def filesystem_type(path: Path, mounts: str | None = None) -> str | None:
    """The type of the filesystem holding ``path``, from /proc/mounts."""
    if mounts is None:
        try:
            mounts = Path("/proc/mounts").read_text()
        except OSError:
            return None
    target = str(Path(path).absolute())
    best, kind = "", None
    for line in mounts.splitlines():
        fields = line.split()
        if len(fields) < 3:
            continue
        point = fields[1].replace("\\040", " ")
        if (target == point or target.startswith(point.rstrip("/") + "/")) and len(point) >= len(best):
            best, kind = point, fields[2]
    return kind


def start(job_id: str, upload: Path) -> threading.Thread | None:
    """Copy ``upload`` to this host's disk in the background when it lives on
    a network share; the thread copying it, or None when no copy is made."""
    if not settings.upload_copies or filesystem_type(upload) not in NETWORK_FILESYSTEMS:
        return None
    thread = threading.Thread(target=_copy, args=(job_id, Path(upload)), name=f"upload-copy-{job_id}", daemon=True)
    thread.start()
    return thread


def _copy(job_id: str, upload: Path) -> None:
    directory = _directory(job_id)
    try:
        before = upload.stat()
        copies_dir().mkdir(parents=True, exist_ok=True)
        free = shutil.disk_usage(copies_dir()).free
        if free - before.st_size < settings.upload_copies_min_free_bytes:
            logger.info("[%s] not copying the upload here: %d GB free", job_id, free // 10**9)
            return
        shutil.rmtree(directory, ignore_errors=True)
        directory.mkdir()
        started = time.monotonic()
        partial = directory / f".{upload.name}.partial"
        shutil.copyfile(upload, partial)
        after = upload.stat()
        if ((after.st_size, after.st_mtime_ns) != (before.st_size, before.st_mtime_ns)
                or partial.stat().st_size != before.st_size):
            raise OSError("the upload changed while it was copied")
        partial.replace(directory / upload.name)
        source = directory / ".source.json.partial"
        source.write_text(json.dumps({"path": str(upload), "size": before.st_size,
                                      "mtime_ns": before.st_mtime_ns}))
        source.replace(directory / "source.json")
        logger.info("[%s] copied the upload to this host's disk in %.1f s", job_id, time.monotonic() - started)
    except Exception:  # the comparison reads the original instead
        logger.warning("[%s] could not copy the upload to this host's disk", job_id, exc_info=True)
        shutil.rmtree(directory, ignore_errors=True)


def local_copy(job_id: str, upload: str | Path) -> Path | None:
    """This host's copy of ``upload``, or None when there is none or the
    original has changed since it was made."""
    try:
        directory = _directory(job_id)
        source = json.loads((directory / "source.json").read_text())
        current = Path(upload).stat()
        copy = directory / Path(upload).name
        if (source["path"] == str(upload) and source["mtime_ns"] == current.st_mtime_ns
                and source["size"] == current.st_size == copy.stat().st_size):
            return copy
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return None


def sweep(keep=frozenset()) -> None:
    """Remove the copies whose original is gone or changed, unfinished ones and
    any older than MAX_AGE_SECONDS, except those of the job ids in ``keep``."""
    if not copies_dir().is_dir():
        return
    now = time.time()
    for directory in copies_dir().iterdir():
        if not directory.is_dir() or directory.name in keep:
            continue
        try:
            age = now - directory.stat().st_mtime
            if not (directory / "source.json").is_file():
                stale = age > UNFINISHED_SECONDS
            else:
                source = json.loads((directory / "source.json").read_text())
                stale = age > MAX_AGE_SECONDS or local_copy(directory.name, source["path"]) is None
        except (OSError, ValueError, KeyError, TypeError):
            stale = True
        if stale:
            shutil.rmtree(directory, ignore_errors=True)
            logger.info("Removed the upload copy of %s", directory.name)
