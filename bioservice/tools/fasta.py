"""Shared FASTA input helpers.

Uploaded files are identified by their bytes, not their stored filename. Rails
uses canonical names inside each job directory, and older jobs may therefore
contain gzip data at a path named ``genome.fasta``. Keeping this detection in
one place prevents the scan and comparison stages from disagreeing about how
to open the same upload.
"""
from __future__ import annotations

import gzip
from pathlib import Path
from typing import IO


GZIP_MAGIC = b"\x1f\x8b"
ZIP_MAGICS = (b"PK\x03\x04", b"PK\x05\x06", b"PK\x07\x08")


def compression_type(path: str | Path) -> str | None:
    """Return ``gzip``, ``zip``, or ``None`` based on the file signature."""
    fasta_path = Path(path)
    with fasta_path.open("rb") as fh:
        magic = fh.read(4)
    if magic.startswith(GZIP_MAGIC):
        return "gzip"
    if magic in ZIP_MAGICS:
        return "zip"
    return None


def open_fasta_text(path: str | Path) -> IO[str]:
    """Open a plain or gzip FASTA as UTF-8 text using magic-byte detection.

    ZIP archives are deliberately rejected here. Rails extracts their single
    FASTA entry while accepting the upload so downstream tools receive a normal
    plain/gzip file and never need archive-specific path selection.
    """
    fasta_path = Path(path)
    kind = compression_type(fasta_path)
    if kind == "gzip":
        return gzip.open(fasta_path, "rt", encoding="utf-8")
    if kind == "zip":
        raise ValueError(
            f"ZIP archive reached the FASTA pipeline without extraction: {fasta_path}"
        )
    return fasta_path.open("r", encoding="utf-8")


def open_fasta_binary(path: str | Path) -> IO[bytes]:
    """Open a plain or gzip FASTA as bytes, detected as open_fasta_text does."""
    fasta_path = Path(path)
    kind = compression_type(fasta_path)
    if kind == "gzip":
        return gzip.open(fasta_path, "rb")
    if kind == "zip":
        raise ValueError(
            f"ZIP archive reached the FASTA pipeline without extraction: {fasta_path}"
        )
    return fasta_path.open("rb")
