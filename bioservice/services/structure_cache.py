"""The shared cache of public protein structures, under DATA_DIR/structures.

A structure from PDB or AlphaFold DB is public and the same for every visitor,
so it is fetched once and served from here to everyone; it is not a
submission's artifact and has no submission's retention clock.

    structures/
      pdb/<pdb_id>/entry.cif + manifest.json         refreshed after 30 days
      afdb/<model_id>-v<n>/model.cif, pae.json + manifest.json
      lookups/<source>/<accession>.json              API answers, 24 hours

An AlphaFold DB model is immutable once versioned, so its directory names the
version and never needs refreshing. A PDB entry keeps its ID through
remediations, so it is refetched after REFRESH_DAYS. Ages are measured from the
fetch time recorded beside each file, never from file modification times, which
a data relocation (rake data:relocate_paths after a copy) resets. Each manifest records the
URL, size, SHA-256 and fetch time of every file, which is what lets a reader
say exactly which release a structure came from.

Every write goes to a uniquely named temporary file that is renamed into place:
two requests for the same protein at once both succeed, and a reader never sees
half a file. (ComparativeJson.atomic_write_json shares one `.tmp` name between
writers, so it is not used here.)
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

from config import settings
from tools.structure_sources import PUBLIC_FILE_MODE
from tools.structure_sources import download as _download

LOOKUP_TTL_SECONDS = 24 * 3600
REFRESH_DAYS = int(os.getenv("STRUCTURE_REFRESH_DAYS", "30"))

# Every path component comes from an accession or model ID; anything else is
# refused rather than joined into a path.
_SAFE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,63}$")

LICENCES = {
    "pdb": "CC0 1.0 (wwPDB)",
    "afdb": "CC BY 4.0 (AlphaFold DB, EMBL-EBI and Google DeepMind)",
}


def structures_root() -> Path:
    override = os.getenv("STRUCTURE_CACHE_DIR")
    return Path(override) if override else Path(settings.data_dir) / "structures"


def _safe(part: str) -> str:
    if not _SAFE.match(part or "") or ".." in part:
        raise ValueError(f"not a structure identifier: {part!r}")
    return part


def write_json_atomically(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".part")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, ensure_ascii=False)
        Path(tmp_name).chmod(PUBLIC_FILE_MODE)   # mkstemp's 0600 would survive the rename
        Path(tmp_name).replace(path)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)


def cached_lookup(source: str, key: str, fetch: Callable[[], object], *,
                  ttl: int = LOOKUP_TTL_SECONDS, root: Path | None = None,
                  now: Callable[[], float] = time.time):
    """`fetch()`'s answer, from the cache when it is younger than `ttl`.

    "No structures" (None or []) is cached like any other answer, so a protein
    nobody has solved is not asked about again on every click. A fetch that
    raises is not cached.
    """
    path = (root or structures_root()) / "lookups" / _safe(source) / f"{_safe(key)}.json"
    try:
        cached = json.loads(path.read_text(encoding="utf-8"))
        if now() - float(cached["fetched_epoch"]) < ttl:
            return cached["answer"]
    except (OSError, ValueError, KeyError, TypeError):
        pass  # absent or unreadable: fetch and overwrite it
    answer = fetch()
    write_json_atomically(path, {"answer": answer, "fetched_at": _iso(now()), "fetched_epoch": now()})
    return answer


@dataclass(frozen=True)
class CachedFile:
    path: Path        # absolute, on this host
    relative: str     # under the structures root, e.g. "afdb/AF-Q07973-F1-v6/model.cif"
    sha256: str
    bytes: int
    fetched_at: str


def cached_file(source: str, directory: str, filename: str, url: str, *, gunzip: bool = False,
                version: str | None = None, refresh_days: int | None = None,
                root: Path | None = None, download: Callable = _download,
                now: Callable[[], float] = time.time) -> CachedFile:
    """The file at `<root>/<source>/<directory>/<filename>`, downloading it from
    `url` when it is missing, or older than `refresh_days` when that is set.

    Raises StructureSourceError when it cannot be downloaded; a stale copy is
    not served in its place, because its manifest would then describe a fetch
    that did not happen.
    """
    root = root or structures_root()
    folder = root / _safe(source) / _safe(directory)
    path = folder / _safe(filename)
    manifest_path = folder / "manifest.json"
    manifest = _read_manifest(manifest_path)
    entry = manifest.get("files", {}).get(filename)

    fresh = path.exists() and entry is not None
    if fresh and refresh_days is not None:
        fresh = now() - float(entry.get("fetched_epoch", 0)) < refresh_days * 86400
    if not fresh:
        download(url, path, gunzip=gunzip)
        entry = {"url": url, "bytes": path.stat().st_size, "sha256": _sha256(path),
                 "fetched_at": _iso(now()), "fetched_epoch": now()}
        manifest = _read_manifest(manifest_path)  # another request may have added a file
        manifest.update({"source": source, "id": directory, "licence": LICENCES.get(source)})
        if version is not None:
            manifest["version"] = version
        manifest.setdefault("files", {})[filename] = entry
        write_json_atomically(manifest_path, manifest)

    return CachedFile(path=path, relative=str(path.relative_to(root)), sha256=entry["sha256"],
                      bytes=entry["bytes"], fetched_at=entry["fetched_at"])


def _read_manifest(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _iso(seconds: float) -> str:
    return datetime.fromtimestamp(seconds, tz=timezone.utc).isoformat(timespec="seconds")
