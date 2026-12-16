"""Writes the per-genome reference FASTA the rest of the stack reads sequence from.

`chromosomes.sequence` used to hold every base in Postgres; the 2026-07-21
migration dropped that column and moved the authority on disk, to a bgzip'd
per-genome FASTA plus its samtools `.fai` index. Rails' `ReferenceSequence`
already reads through `samtools faidx`, and `rake reference_fasta:export` wrote
the files for the genomes that existed at the time — by reading the column it
was about to lose.

Nothing wrote them for a *newly built* genome, which left the reference pipeline
handing Rails sequence for a column that no longer exists. This module is that
missing half: the NCBI per-chromosome `.fna` files are already in the build's
work directory, so the FASTA is assembled from them before the work directory is
removed.

The record names must be the RefSeq accessions Rails stores in
`chromosomes.chr_accession`, because that is what it passes to `samtools faidx`
as the region. NCBI's own headers carry the accession plus a description
(``>NC_010443.6 Sus scrofa breed mixed chromosome 1, Sscrofa11.1``); only the
first token survives here.

Bodies are streamed through verbatim rather than re-wrapped. faidx requires a
consistent line width *within* a record, which NCBI already guarantees, and
re-wrapping a 250 Mbp chromosome would cost a second pass over every base for
nothing.
"""
from __future__ import annotations

import hashlib
import os
import subprocess
from typing import Iterable, Sequence

from variants import binaries

# 8 MiB: large enough that a 250 Mbp chromosome moves in ~30 reads, small enough
# that peak RSS stays flat no matter how big the genome is.
_CHUNK = 8 * 1024 * 1024


class ReferenceFastaError(RuntimeError):
    """The FASTA could not be written, or did not survive its own verification."""


def write_reference_fasta(
    accession: str,
    contigs: Sequence[tuple[str, str]],
    genome_dir: str,
) -> dict:
    """Assemble `<genome_dir>/<accession>.fna.gz` from per-chromosome FASTA files.

    `contigs` is an ordered sequence of `(chr_accession, fna_path)` — the same
    order and membership as the `chromosomes.jsonl` rows, so every contig Rails
    persists can be seeked in the index.

    Returns `{"reference_fasta_path", "reference_fai_path", "reference_fasta_md5"}`.
    Raises `ReferenceFastaError` if anything is missing or inconsistent; the
    caller decides whether that sinks the build.
    """
    if not contigs:
        raise ReferenceFastaError("no contigs to write")

    missing = [path for _acc, path in contigs if not path or not os.path.exists(path)]
    if missing:
        raise ReferenceFastaError(
            f"{len(missing)} chromosome FASTA file(s) are gone from the work "
            f"directory, e.g. {missing[0]!r}"
        )

    os.makedirs(genome_dir, exist_ok=True)
    gz_path = os.path.join(genome_dir, f"{accession}.fna.gz")
    fai_path = f"{gz_path}.fai"
    gzi_path = f"{gz_path}.gzi"
    partial = f"{gz_path}.partial"

    bgzip = binaries.resolve("bgzip")
    samtools = binaries.resolve("samtools")

    try:
        _bgzip_contigs(bgzip, contigs, partial)
        os.replace(partial, gz_path)
        _faidx(samtools, gz_path)
        _verify(fai_path, [acc for acc, _path in contigs])
    except Exception:
        for path in (partial, gz_path, fai_path, gzi_path):
            _unlink(path)
        raise

    return {
        "reference_fasta_path": gz_path,
        "reference_fai_path": fai_path,
        "reference_fasta_md5": _md5(gz_path),
    }


def _bgzip_contigs(bgzip: str, contigs: Sequence[tuple[str, str]], out_path: str) -> None:
    """Stream every contig into one block-compressed file, renaming the headers."""
    with open(out_path, "wb") as out:
        try:
            proc = subprocess.Popen(
                [bgzip, "-c"], stdin=subprocess.PIPE, stdout=out, stderr=subprocess.PIPE
            )
        except FileNotFoundError as exc:
            raise ReferenceFastaError(
                f"{bgzip} not found; set BGZIP_BIN or HTSLIB_BIN_DIR"
            ) from exc

        try:
            for chr_accession, fna_path in contigs:
                proc.stdin.write(f">{chr_accession}\n".encode())
                for chunk in _body_chunks(fna_path):
                    proc.stdin.write(chunk)
            proc.stdin.close()
        except BrokenPipeError as exc:
            proc.wait()
            raise ReferenceFastaError(
                f"bgzip exited early: {proc.stderr.read().decode(errors='replace').strip()}"
            ) from exc

        stderr = proc.stderr.read().decode(errors="replace").strip()
        if proc.wait() != 0:
            raise ReferenceFastaError(f"bgzip failed: {stderr or 'no output'}")


def _body_chunks(fna_path: str) -> Iterable[bytes]:
    """The sequence lines of a single-record FASTA, header dropped.

    Yields raw bytes in fixed-size chunks; the only per-line work is finding the
    end of the header. A final newline is added when the source file lacks one,
    so the next contig's header cannot be appended to the last sequence line.
    """
    with open(fna_path, "rb") as fh:
        first = fh.readline()
        if not first.startswith(b">"):
            # Not a header: the file is either empty or not FASTA at all. Feeding
            # it through would silently corrupt the record we just named.
            raise ReferenceFastaError(f"{fna_path!r} does not start with a FASTA header")

        last = b"\n"
        while True:
            chunk = fh.read(_CHUNK)
            if not chunk:
                break
            if b">" in chunk:
                raise ReferenceFastaError(
                    f"{fna_path!r} holds more than one FASTA record; expected one "
                    "per chromosome"
                )
            last = chunk[-1:]
            yield chunk

        if last != b"\n":
            yield b"\n"


def _faidx(samtools: str, gz_path: str) -> None:
    try:
        proc = subprocess.run(
            [samtools, "faidx", gz_path], capture_output=True, text=True, timeout=3600
        )
    except FileNotFoundError as exc:
        raise ReferenceFastaError(
            f"{samtools} not found; set SAMTOOLS_BIN or put samtools on PATH"
        ) from exc
    except subprocess.TimeoutExpired as exc:
        raise ReferenceFastaError("samtools faidx timed out after an hour") from exc

    if proc.returncode != 0:
        # The usual cause is a record whose sequence lines are not all the same
        # width, which faidx cannot index.
        raise ReferenceFastaError(f"samtools faidx failed: {proc.stderr.strip()}")


def _verify(fai_path: str, expected: Sequence[str]) -> None:
    """Every contig indexed, named exactly as Rails will ask for it, nothing extra."""
    if not os.path.exists(fai_path):
        raise ReferenceFastaError("samtools faidx produced no index")

    with open(fai_path, encoding="utf-8") as fh:
        indexed = [line.split("\t", 1)[0] for line in fh if line.strip()]

    if indexed != list(expected):
        missing = [acc for acc in expected if acc not in set(indexed)]
        detail = f"missing {missing[:3]}" if missing else "order differs"
        raise ReferenceFastaError(
            f"index holds {len(indexed)} contig(s), expected {len(expected)} ({detail})"
        )


def _md5(path: str) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(_CHUNK), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _unlink(path: str) -> None:
    try:
        os.unlink(path)
    except OSError:
        pass
