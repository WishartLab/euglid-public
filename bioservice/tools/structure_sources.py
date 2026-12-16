"""Where a protein's structures come from: PDBe for experimental ones,
AlphaFold DB for predicted ones.

Both answers are keyed by UniProt accession and both are public, so nothing a
submitter uploaded is sent: the request names a protein, never a variant.

* **PDBe's graph API, `uniprot/unipdb/{accession}`**: every PDB entry holding
  the protein, its best chain, method and resolution, and which residues are
  *observed*, in UniProt numbering. One call ranks the experimental tier.
  `mappings/best_structures` is not used: its "coverage" is the UniProt range a
  chain is mapped to, not the residues modelled. On 2026-11-17 it reported KCNQ2
  entry 22ay as coverage 1.0 over 1-872, and the file models 70-329.
* **AlphaFold DB's `/api/prediction/{accession}`**: the models for an entry and
  its isoforms, each with an MD5 of its sequence (`sequenceChecksum`), which is
  what lets a caller take only a model of exactly its protein.

AlphaFold DB's file host answers curl's default User-Agent with 403 and serves
anything else, so every request names this service.
"""
from __future__ import annotations

import gzip
import os
import tempfile
import time
from functools import partial
from pathlib import Path
from typing import Callable

import requests

from tools.uniprot_rest import get_json

USER_AGENT = "EUGLID-bioservice/1.0 (+https://euglid.ca)"

PDBE_UNIPDB = "https://www.ebi.ac.uk/pdbe/graph-api/uniprot/unipdb/{accession}"
PDBE_ENTRY_CIF = "https://www.ebi.ac.uk/pdbe/entry-files/download/{pdb_id}_updated.cif.gz"
AFDB_PREDICTION = "https://alphafold.ebi.ac.uk/api/prediction/{accession}"

# A structure the 3D view can still draw. A whole ribosome or virus capsid is
# hundreds of megabytes and is never the best chain for a human variant anyway.
MAX_FILE_BYTES = int(os.getenv("STRUCTURE_MAX_FILE_BYTES", str(150 * 1024 * 1024)))
TIMEOUT = int(os.getenv("STRUCTURE_HTTP_TIMEOUT", "30"))
# What every other file under DATA_DIR gets from the usual umask of 022.
PUBLIC_FILE_MODE = 0o644

_get = partial(requests.get, headers={"User-Agent": USER_AGENT})


class StructureSourceError(RuntimeError):
    """A source could not be read: unreachable, failing, or answering nonsense.
    Distinct from "no structure", which is an empty answer, not an error."""


def _json_or_none(url: str, *, label: str, get: Callable, sleep: Callable) -> dict | list | None:
    """The parsed body, or None when the source has nothing for this protein (404).
    Retries a dropped connection, 429 or 5xx (tools.uniprot_rest), then raises."""
    try:
        payload, _ = get_json(url, None, label=label, attempts=3, backoff=2.0,
                              timeout=TIMEOUT, get=get, sleep=sleep)
        return payload
    except requests.HTTPError as exc:
        if exc.response is not None and exc.response.status_code == 404:
            return None
        raise StructureSourceError(f"{label}: {exc}") from exc
    except RuntimeError as exc:
        raise StructureSourceError(str(exc)) from exc


def pdbe_entries(accession: str, *, get: Callable = _get, sleep: Callable = time.sleep) -> dict | None:
    """PDBe's unipdb answer for one UniProt accession: `{"sequence", "length",
    "data": [entry, ...]}`, or None when no PDB entry holds the protein.

    `sequence` is the UniProt canonical sequence the residue indices count on.
    """
    payload = _json_or_none(PDBE_UNIPDB.format(accession=accession),
                            label=f"PDBe entries for {accession}", get=get, sleep=sleep)
    if payload is None:
        return None
    if not isinstance(payload, dict) or accession not in payload:
        raise StructureSourceError(f"PDBe entries for {accession}: unexpected answer")
    return payload[accession]


def alphafold_models(accession: str, *, get: Callable = _get, sleep: Callable = time.sleep) -> list[dict]:
    """AlphaFold DB's models for an accession or isoform (`P19174-2`); [] when it
    has none. An entry's answer can include its isoforms' models."""
    payload = _json_or_none(AFDB_PREDICTION.format(accession=accession),
                            label=f"AlphaFold DB models for {accession}", get=get, sleep=sleep)
    if payload is None:
        return []
    if not isinstance(payload, list):
        raise StructureSourceError(f"AlphaFold DB models for {accession}: unexpected answer")
    return payload


def download(url: str, dest: Path, *, gunzip: bool = False, max_bytes: int = MAX_FILE_BYTES,
             get: Callable = _get) -> int:
    """Stream `url` into `dest` and return its size in bytes.

    Written to a temporary file beside `dest` and renamed into place, so a
    reader never sees half a file and a failed download leaves nothing behind.
    `gunzip` decompresses on the way (PDBe serves entries gzipped); `max_bytes`
    applies to what lands on disk.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(dir=dest.parent, prefix=f".{dest.name}.", suffix=".part")
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, "wb") as out:
            try:
                response = get(url, stream=True, timeout=TIMEOUT)
                response.raise_for_status()
            except requests.RequestException as exc:
                raise StructureSourceError(f"download of {url} failed: {exc}") from exc
            raw = response.raw
            raw.decode_content = True
            source = gzip.GzipFile(fileobj=raw) if gunzip else raw
            written = 0
            while chunk := source.read(1024 * 1024):
                written += len(chunk)
                if written > max_bytes:
                    raise StructureSourceError(
                        f"{url} is larger than {max_bytes // (1024 * 1024)} MB, too large to show")
                out.write(chunk)
        if written == 0:
            raise StructureSourceError(f"{url} was empty")
        # mkstemp creates the file owner-only (0600) and the rename keeps that;
        # the cache is public data, readable like the rest of DATA_DIR.
        tmp.chmod(PUBLIC_FILE_MODE)
        tmp.replace(dest)
        return written
    except (OSError, EOFError) as exc:
        raise StructureSourceError(f"download of {url} failed: {exc}") from exc
    finally:
        if tmp.exists():
            tmp.unlink()


