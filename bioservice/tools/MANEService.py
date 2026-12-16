"""MANE Select for human GRCh38, read from NCBI's MANE release summary.

MANE Select is the one transcript per human protein-coding gene that RefSeq and
Ensembl agree on; ClinVar, VEP and the clinical literature number residues on
its protein. NCBI's GRCh38 annotation marks it with `tag=MANE Select` in the
GFF3, but only where the transcript matches the genome exactly. Where GRCh38
differs from it, the transcript is annotated without the tag. CASP8AP2's has
"1 substitution and aligns at 99% coverage". A walk that reads tags alone then
falls back to the longest CDS for that gene, and the stored protein is not the
one a variant's residue is numbered on.

On 2026-12-14, RefSeq release RS_2025_08 against MANE v1.5: 19,219 genes had the
tag on MANE's transcript, and 28 more had MANE's transcript annotated but
untagged. RS_2026_11 left 22 untagged. The summary file names all of them, so
the gene-records pass reads it for a GRCh38 build and prefers the transcript it
names whenever the annotation holds that transcript.
"""
from __future__ import annotations

import gzip
import logging
import os
import re
import time
from pathlib import Path

import requests

logger = logging.getLogger(__name__)

MANE_CURRENT_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/"
SUMMARY_NAME = re.compile(r"MANE\.GRCh38\.v(\d+(?:\.\d+)*)\.summary\.txt\.gz")
# MANE is defined on GRCh38: RefSeq's GRCh38 assembly, any patch release.
GRCH38_REFSEQ_PREFIX = "GCF_000001405."
CACHE_MAX_AGE_S = 30 * 24 * 3600


def applies_to(accession: str | None) -> bool:
    """Whether MANE Select names transcripts on this assembly's annotation."""
    return bool(accession) and accession.startswith(GRCH38_REFSEQ_PREFIX)


def parse_summary(lines) -> dict[str, str]:
    """GeneID -> the MANE Select RefSeq transcript (versioned), from summary rows.

    Columns are found by header name. MANE Plus Clinical rows are skipped: they
    are a second transcript for a gene, and the gene's one stored protein is
    its MANE Select.
    """
    header: list[str] | None = None
    mapping: dict[str, str] = {}
    for raw in lines:
        line = raw.rstrip("\n")
        if not line:
            continue
        fields = line.split("\t")
        if header is None:
            header = [name.lstrip("#") for name in fields]
            gene_col = header.index("NCBI_GeneID")
            nuc_col = header.index("RefSeq_nuc")
            status_col = header.index("MANE_status")
            continue
        if len(fields) <= max(gene_col, nuc_col, status_col) or fields[status_col] != "MANE Select":
            continue
        gene_id = fields[gene_col].removeprefix("GeneID:")
        if gene_id and fields[nuc_col]:
            mapping[gene_id] = fields[nuc_col]
    if header is None:
        raise ValueError("MANE summary is empty")
    return mapping


def _get(url: str, *, timeout: int, attempts: int = 3) -> requests.Response:
    last_error: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            response = requests.get(url, timeout=timeout)
            if response.status_code == 200:
                return response
            last_error = RuntimeError(f"HTTP {response.status_code}")
        except requests.RequestException as exc:
            last_error = exc
        logger.warning("MANE download %s attempt %d/%d failed: %s", url, attempt, attempts, last_error)
        if attempt < attempts:
            time.sleep(5 * attempt)
    raise RuntimeError(f"could not download {url}: {last_error}")


def _current_summary_name() -> str:
    listing = _get(MANE_CURRENT_URL, timeout=60).text
    names = sorted(set(SUMMARY_NAME.findall(listing)), key=lambda v: tuple(int(p) for p in v.split(".")))
    if not names:
        raise RuntimeError(f"no MANE.GRCh38.v*.summary.txt.gz listed at {MANE_CURRENT_URL}")
    return f"MANE.GRCh38.v{names[-1]}.summary.txt.gz"


def load_mane_select(cache_dir: Path) -> tuple[dict[str, str], dict]:
    """GeneID -> MANE Select transcript for the current MANE release, and its metadata.

    The summary is cached under `cache_dir` for 30 days, as the InterPro files
    are. A failure raises, so a GRCh38 build never quietly falls back to the
    tags alone.
    """
    cache_dir.mkdir(parents=True, exist_ok=True)
    cached = sorted(cache_dir.glob("MANE.GRCh38.v*.summary.txt.gz"), key=lambda p: p.stat().st_mtime)
    if cached and time.time() - cached[-1].stat().st_mtime < CACHE_MAX_AGE_S:
        path = cached[-1]
    else:
        name = _current_summary_name()
        path = cache_dir / name
        response = _get(MANE_CURRENT_URL + name, timeout=300)
        partial = path.with_suffix(path.suffix + ".partial")
        partial.write_bytes(response.content)
        os.replace(partial, path)
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        mapping = parse_summary(handle)
    release = SUMMARY_NAME.fullmatch(path.name).group(1)
    return mapping, {"mane_release": release, "mane_select_genes": len(mapping)}
