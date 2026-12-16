"""Checks an uploaded file passes before any tool reads it.

A gzip or BGZF file cut short (an interrupted download or copy) still opens:
htslib only warns "No BGZF EOF marker; file may be truncated", and `bcftools
norm` exits 0 having read the part that is there. A truncated human VCF was
ingested and reported complete with 19% of its records (NAR readiness test,
14 December 2026). `bgzip -t` reads the whole stream and fails on both BGZF
and ordinary gzip that ends early, so every compressed upload is tested
before it is used, and refused in words when it fails.

Python's gzip reader raises EOFError on the same files; `incomplete_message`
turns that into the same sentence for readers that stream an upload
themselves (the FASTA scan, the eukaryote VCF check).
"""
from __future__ import annotations

import gzip
import subprocess
import zlib
from pathlib import Path

INCOMPLETE = (
    "{name} is incomplete: its compressed data stops before the end of the file, as happens when a "
    "download or copy is cut short. Download or copy it again, check it with `gzip -t` (no output "
    "means the file is whole), and submit it again."
)
NO_RECORDS = (
    "{name} has no variant records: it holds header lines only. Check that the export or filter that "
    "wrote it kept its variants, and submit a VCF with at least one record."
)

# What Python's gzip and zlib raise on a stream that ends early or is corrupt.
TRUNCATION_ERRORS = (EOFError, zlib.error, gzip.BadGzipFile)


class UploadIncomplete(ValueError):
    """The upload is cut short or corrupt; a retry reads the same bytes."""


def is_gzip(path) -> bool:
    try:
        with open(path, "rb") as stream:
            return stream.read(2) == b"\x1f\x8b"
    except OSError:
        return False


def incomplete_message(label: str = "The file") -> str:
    return INCOMPLETE.format(name=label)


def check_intact(path, label: str = "The file", threads: int = 1) -> None:
    """Raise UploadIncomplete unless a gzip/BGZF file decompresses to its end.

    Plain-text files pass: there is no stream to end early. `label` names the
    file by its part in the submission ("The proband's VCF"): the name it is
    stored under here is not necessarily the one the submitter chose.
    """
    if not is_gzip(path):
        return
    proc = subprocess.run(["bgzip", "-t", "-@", str(max(1, threads)), str(path)],
                          capture_output=True, text=True, errors="replace")
    if proc.returncode != 0:
        raise UploadIncomplete(incomplete_message(label))


def has_records(path) -> bool:
    """Whether a VCF (plain or compressed) holds a line that is not a header.

    Reads only as far as the first record. An unreadable stream counts as
    having none here; check_intact is what says why.
    """
    opener = gzip.open if is_gzip(path) else open
    try:
        with opener(path, "rt", errors="replace") as stream:
            return any(line.strip() and not line.startswith("#") for line in stream)
    except (OSError, *TRUNCATION_ERRORS):
        return False
