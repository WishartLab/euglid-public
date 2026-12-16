"""Copies of reference signatures on this host's own disk, when they live on a
network share.

On the pipeline host the genomes directory is the production host's data
volume over NFS (through WireGuard, from spinning disks). Scoring an upload
reads every reference's coarse sketch and the finalists' full ones, and reads
each file three times: branchwater's manysearch scores it, a Python process
reads it again for its MD5 and sketch parameters (tools/sourmash.py), and the
receipt hashes it. For a primate upload that took 92 s when the files had
fallen out of memory and 21 s when they had not (10 November 2026).

A reference's signature changes only when the reference is rebuilt. So the
first read copies it here and keeps what scoring needs to know about it: its
SHA-256 (hashed while copying), and its MD5, sketch parameters and hash count
(``remember``, from the search that described it). Later reads use the copy
and those values while the original's size, mtime and ctime are unchanged, as
``cached_reference_scan`` trusts them. Off a network share (production,
development) nothing is copied and nothing changes.

Each reference has a directory under WORK_DIR/signature-copies named by a hash
of the original's path. The copy is stored under its own SHA-256, so an entry
always names the bytes it describes, even if two matchings refresh the same
reference at once; ``entry.json``, written last, records the original and its
fingerprint.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import hashlib
import json
import logging
import os
from pathlib import Path
import shutil
import time
import uuid

from config import settings
from services.upload_copies import NETWORK_FILESYSTEMS, filesystem_type

logger = logging.getLogger(__name__)

ENTRY = "entry.json"
FORMAT = "signature-copy-v1"
_COPY_BLOCK = 8 * 1024 * 1024
# A superseded copy this old is no longer being read by a matching.
STALE_SECONDS = 3600


@dataclass
class Reference:
    """One reference signature as scoring should read it.

    ``path`` is the local copy, or the original when it is not on a network
    share or could not be copied. ``sha256`` and ``described`` (``(parameters,
    md5, hash_count)``, as ``tools.sourmash._describe_reference`` gives) are
    known values of those bytes, or None to compute as before.
    """
    original: str
    path: str
    sha256: str | None = None
    described: tuple | None = None
    copied: bool = False

    @property
    def local(self) -> bool:
        return self.path != self.original


def copies_dir() -> Path:
    return Path(settings.work_dir) / "signature-copies"


def _directory(original: str) -> Path:
    return copies_dir() / hashlib.sha256(original.encode()).hexdigest()[:32]


def _fingerprint(path: Path) -> dict:
    stat = path.stat()
    return {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns, "ctime_ns": stat.st_ctime_ns}


def prepare(paths, *, workers=16) -> list[Reference]:
    """A ``Reference`` for each path, in order, copying those on a network share
    that have no current copy. Never raises for a copy: a reference that cannot
    be copied is read from the original, as before."""
    paths = [str(path) for path in paths]
    if not settings.signature_copies or not paths:
        return [Reference(path, path) for path in paths]
    try:
        mounts = Path("/proc/mounts").read_text()
    except OSError:
        return [Reference(path, path) for path in paths]
    if all(filesystem_type(Path(path), mounts) not in NETWORK_FILESYSTEMS for path in paths):
        return [Reference(path, path) for path in paths]
    try:
        copies_dir().mkdir(parents=True, exist_ok=True)
        room = shutil.disk_usage(copies_dir()).free >= settings.signature_copies_min_free_bytes
    except OSError as exc:
        logger.warning("signature copies unavailable: %s", exc)
        return [Reference(path, path) for path in paths]

    def one(path):
        if filesystem_type(Path(path), mounts) not in NETWORK_FILESYSTEMS:
            return Reference(path, path)
        try:
            return _current(path) or (_copy(path) if room else Reference(path, path))
        except Exception as exc:  # a copy is an optimisation; scoring reads the original
            logger.warning("signature copy of %s failed, reading the original: %s", path, exc)
            return Reference(path, path)

    with ThreadPoolExecutor(min(workers, len(paths))) as pool:
        return list(pool.map(one, paths))


def _current(original: str) -> Reference | None:
    directory = _directory(original)
    try:
        entry = json.loads((directory / ENTRY).read_text())
    except (OSError, ValueError):
        return None
    if not (isinstance(entry, dict) and entry.get("format") == FORMAT and entry.get("original") == original
            and entry.get("fingerprint") == _fingerprint(Path(original))):
        return None
    copy = directory / f"{entry['sha256']}.sig"
    if not copy.is_file() or copy.stat().st_size != entry["fingerprint"]["size"]:
        return None
    described = entry.get("described")
    if described is not None:
        described = (tuple(described[0]), described[1], described[2])
    return Reference(original, str(copy), entry["sha256"], described)


def _copy(original: str) -> Reference:
    source = Path(original)
    directory = _directory(original)
    directory.mkdir(parents=True, exist_ok=True)
    before = _fingerprint(source)
    partial = directory / f".copy-{uuid.uuid4().hex}"
    digest = hashlib.sha256()
    try:
        with source.open("rb") as reader, partial.open("wb") as writer:
            while block := reader.read(_COPY_BLOCK):
                digest.update(block)
                writer.write(block)
        if _fingerprint(source) != before or partial.stat().st_size != before["size"]:
            # Rebuilt while copying: read the original this time.
            partial.unlink(missing_ok=True)
            return Reference(original, original)
        sha256 = digest.hexdigest()
        copy = directory / f"{sha256}.sig"
        os.replace(partial, copy)
    finally:
        partial.unlink(missing_ok=True)
    _write_entry(directory, {"format": FORMAT, "original": original, "fingerprint": before,
                             "sha256": sha256, "described": None,
                             "superseded": _superseded(directory, keep=sha256)})
    return Reference(original, str(copy), sha256, None, copied=True)


def remember(references, described) -> None:
    """Record descriptions a search computed (``described``: copy path ->
    ``(parameters, md5, hash_count)``) in the entries that lacked them."""
    for reference in references:
        if not reference.local or reference.described is not None:
            continue
        value = described.get(str(Path(reference.path).resolve()))
        if value is None:
            continue
        directory = Path(reference.path).parent
        try:
            entry = json.loads((directory / ENTRY).read_text())
            if entry.get("sha256") != reference.sha256:
                continue  # refreshed meanwhile; its own search will describe it
            entry["described"] = [list(value[0]), value[1], value[2]]
            _write_entry(directory, entry)
        except (OSError, ValueError) as exc:
            logger.warning("could not record the description of %s: %s", reference.original, exc)


def _write_entry(directory: Path, entry: dict) -> None:
    partial = directory / f".entry-{uuid.uuid4().hex}"
    partial.write_text(json.dumps(entry))
    os.replace(partial, directory / ENTRY)


def _superseded(directory: Path, keep: str) -> dict:
    """Copies replaced by a rebuild, with when they were replaced. A matching
    handed the old copy just before may still read it, so a copy is removed
    only ``STALE_SECONDS`` after it was replaced."""
    try:
        previous = json.loads((directory / ENTRY).read_text())
    except (OSError, ValueError):
        previous = {}
    now = time.time()
    replaced = dict(previous.get("superseded") or {})
    if previous.get("sha256") and previous["sha256"] != keep:
        replaced.setdefault(previous["sha256"], now)
    replaced.pop(keep, None)
    for sha256, since in list(replaced.items()):
        if now - since >= STALE_SECONDS:
            (directory / f"{sha256}.sig").unlink(missing_ok=True)
            del replaced[sha256]
    return replaced
