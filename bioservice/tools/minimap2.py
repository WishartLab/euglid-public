"""Thin wrapper around the `minimap2` aligner CLI plus a PAF parser.

The comparative pipeline pulls two assemblies, asks minimap2 to align them with
an asm preset, then converts the resulting PAF into the alignment records
embedded in `cgview-comparative-v1` JSON. Both halves of that flow are pure
helpers and have no async / job state — `pipelines/comparative.py` orchestrates.

PAF is 0-based, half-open. The `cgview-comparative-v1` format is 1-based,
inclusive on both ends. `parse_paf()` does the conversion in one place so the
rest of the pipeline only ever sees 1-based-inclusive coordinates.
"""
from __future__ import annotations

import logging
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator

logger = logging.getLogger(__name__)


# Preset → minimap2 `-x` flag. asm5/asm10/asm20 step up the allowed divergence
# (~5% / 10% / 20%) for genome-vs-genome alignment.
SUPPORTED_PRESETS = {"asm5", "asm10", "asm20"}


@dataclass
class PafRecord:
    """One PAF row converted to 1-based, inclusive coordinates."""
    query_name: str
    query_length: int
    query_start: int        # 1-based inclusive
    query_end: int          # 1-based inclusive
    strand: str             # "+" or "-"
    target_name: str
    target_length: int
    target_start: int       # 1-based inclusive
    target_end: int         # 1-based inclusive
    matches: int            # column 10: residue matches
    block_length: int       # column 11: alignment block length
    mapq: int
    cigar: str | None = None
    alignment_type: str | None = None

    @property
    def pident(self) -> float:
        """Percent identity from PAF columns 10/11 — matches as a fraction of
        the alignment block length. PAF doesn't carry a real %ID column, so
        callers that want gap-aware identity should add CIGAR parsing later.
        Returns 0–100, rounded to two decimals."""
        if self.block_length <= 0:
            return 0.0
        return round(100.0 * self.matches / self.block_length, 2)


def have_minimap2() -> bool:
    """True iff a `minimap2` binary is on $PATH. Tests skip the integration
    suite when this is False."""
    return shutil.which("minimap2") is not None


def minimap2_version() -> str | None:
    """Return the `minimap2 --version` string or None if the binary is absent
    or refuses to run. Used for the metadata sidecar; never raises."""
    if not have_minimap2():
        return None
    try:
        result = subprocess.run(
            ["minimap2", "--version"],
            capture_output=True, text=True, timeout=10,
        )
        if result.returncode == 0:
            return (result.stdout or "").strip() or None
    except (subprocess.SubprocessError, OSError) as exc:
        logger.debug("minimap2 --version failed: %s", exc)
    return None


_MINIBATCH = re.compile(r"^[1-9][0-9]*[KMGkmg]?$")


def run_minimap2(
    target_fasta: Path,
    query_fasta: Path,
    output_paf: Path,
    *,
    preset: str = "asm10",
    threads: int = 4,
    timeout: int | None = None,
    eqx: bool = False,
    minibatch: str | None = None,
) -> Path:
    """Run minimap2 in asm-preset mode and write PAF to `output_paf`.

    Both inputs must be readable FASTAs. We don't pre-index — for assembly-
    scale inputs minimap2's in-memory index is fast enough and dumping a
    persistent `.mmi` would add another cache-invalidation surface.

    `minibatch` is minimap2's `-K`, the query bases mapped per batch (e.g.
    "2G"). Each query is mapped on one thread, and a batch ends only when its
    slowest query does, so a larger batch keeps more threads busy; it does not
    change the alignments.
    """
    if minibatch is not None and not _MINIBATCH.match(str(minibatch)):
        raise ValueError(f"Invalid minimap2 mini-batch size {minibatch!r}; expected a number with K, M or G")
    if preset not in SUPPORTED_PRESETS:
        raise ValueError(
            f"Unsupported minimap2 preset {preset!r}; "
            f"expected one of {sorted(SUPPORTED_PRESETS)}"
        )
    if not target_fasta.exists():
        raise FileNotFoundError(f"target FASTA missing: {target_fasta}")
    if not query_fasta.exists():
        raise FileNotFoundError(f"query FASTA missing: {query_fasta}")
    output_paf.parent.mkdir(parents=True, exist_ok=True)

    cmd = [
        "minimap2",
        "-x", preset,
        "-t", str(threads),
        "-c",                       # emit CIGAR / match counts in column 10/11
        "--secondary=no",
        *(["-K", str(minibatch)] if minibatch else []),
        "-o", str(output_paf),
        str(target_fasta), str(query_fasta),
    ]
    if eqx:
        cmd.insert(1, "--eqx")
    logger.info("Running minimap2: %s", " ".join(cmd))
    result = subprocess.run(
        cmd, capture_output=True, text=True, timeout=timeout,
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"minimap2 failed (rc={result.returncode}): "
            f"{(result.stderr or '')[:2000]}"
        )
    if not output_paf.exists():
        raise FileNotFoundError("minimap2 exited successfully without its PAF artifact")
    if output_paf.stat().st_size == 0:
        # minimap2 exits 0 on "no alignments" — that's a legitimate outcome
        # (e.g. two unrelated mitogenomes), but the caller's expecting a real
        # file so create an empty one explicitly.
        output_paf.touch()
    return output_paf


def parse_paf_lines(lines: Iterable[str], *, strict=False) -> Iterator[PafRecord]:
    """Yield `PafRecord` objects from raw PAF lines.

    PAF columns are tab-separated. Columns 1–12 are required; SAM-style tags
    follow. We convert the 0-based half-open `[start, end)` coordinates to
    1-based inclusive `[start+1, end]` here so downstream callers don't have
    to know the source format.
    """
    for raw in lines:
        line = raw.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 12:
            if strict:
                raise ValueError("Malformed PAF row: fewer than 12 columns")
            logger.warning("Skipping malformed PAF row (cols=%d): %s",
                           len(cols), line[:120])
            continue
        try:
            query_name    = cols[0]
            query_length  = int(cols[1])
            query_start_0 = int(cols[2])
            query_end_0   = int(cols[3])
            strand        = cols[4]
            target_name   = cols[5]
            target_length = int(cols[6])
            target_start_0 = int(cols[7])
            target_end_0   = int(cols[8])
            matches       = int(cols[9])
            block_length  = int(cols[10])
            mapq          = int(cols[11])
        except ValueError as exc:
            if strict:
                raise ValueError("Malformed numeric PAF column") from exc
            logger.warning("Skipping PAF row with non-numeric column: %s (%s)",
                           line[:120], exc)
            continue
        if strand not in ("+", "-"):
            if strict:
                raise ValueError("Invalid PAF strand")
            logger.warning("Skipping PAF row with invalid strand %r: %s",
                           strand, line[:120])
            continue
        yield PafRecord(
            query_name=query_name,
            query_length=query_length,
            query_start=query_start_0 + 1,
            query_end=query_end_0,           # half-open end == inclusive end after +1/-0
            strand=strand,
            target_name=target_name,
            target_length=target_length,
            target_start=target_start_0 + 1,
            target_end=target_end_0,
            matches=matches,
            block_length=block_length,
            mapq=mapq,
            cigar=next((c[5:] for c in cols[12:] if c.startswith("cg:Z:")), None),
            alignment_type=next((c[5:] for c in cols[12:] if c.startswith("tp:A:")), None),
        )


def parse_paf_file(paf_path: Path, *, strict=False) -> list[PafRecord]:
    """Read a PAF file from disk into a list of parsed records."""
    if not paf_path.exists():
        if strict:
            raise FileNotFoundError("Alignment PAF is missing")
        return []
    with paf_path.open("r", encoding="utf-8") as fh:
        return list(parse_paf_lines(fh, strict=strict))
