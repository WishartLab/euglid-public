"""Pure JSON-building helpers for the `cgview-comparative-v1` artifact.

Splitting this off from `pipelines/comparative.py` keeps the orchestrator
short and lets unit tests build a JSON object from a hand-crafted list of
`PafRecord`s without touching the filesystem or NCBI.
"""
from __future__ import annotations

import json
import logging
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Sequence

from tools.minimap2 import PafRecord

logger = logging.getLogger(__name__)

FORMAT_VERSION = "cgview-comparative-v1"

# Default pipeline parameters embedded in every JSON output. Producers can
# override any of these per-call but the defaults match the bioservice's
# documented pipeline.
DEFAULT_PIPELINE_PARAMETERS: dict = {
    "aligner": "minimap2",
    "preset": "asm10",
    "min_alignment_length_for_json": 1000,
    "min_identity_for_json": None,
    "layout_mode": "single-ring",
    "genome_gap_degrees": 32,
    "chromosome_gap_degrees": 1.6,
    "chromosome_gap_style": "open-label-bands",
    "genome_span": "proportional",
    "link_style": "interior-chords",
    "backbone_decoration": "arc",
}

DEFAULT_LAYOUT: dict = {
    "mode": "single-ring",
    "ring_order": ["target", "query"],
    "genome_gap_degrees": 32,
    "chromosome_gap_degrees": 1.6,
    "chromosome_gap_style": "open-label-bands",
    "genome_span": "proportional",
    "link_style": "interior-chords",
    "backbone_decoration": "arc",
}


_ACCESSION_RE = re.compile(r"^GC[AF]_\d+\.\d+$")


def validate_accession(accession: str) -> str:
    """Reject malformed accessions; canonicalise whitespace/case.

    NCBI assembly accessions look like `GCA_000001405.15` or
    `GCF_000001405.40`. We strip whitespace and uppercase the prefix so
    `gca_000001405.15` round-trips to a stable cache key, but otherwise we
    don't munge the string — the period before the version number is
    filesystem-safe everywhere we care about.
    """
    if not isinstance(accession, str):
        raise ValueError(f"accession must be a string, got {type(accession).__name__}")
    cleaned = accession.strip()
    if not cleaned:
        raise ValueError("accession is empty")
    # Normalise the prefix only (GCA/GCF) so case differences don't break
    # caching. Leave the numeric body alone.
    upper = cleaned.upper()
    if not _ACCESSION_RE.match(upper):
        raise ValueError(
            f"Invalid accession format: {accession!r}; "
            "expected GCA_<digits>.<version> or GCF_<digits>.<version>"
        )
    return upper


def canonicalize_pair(
    target_accession: str,
    query_accession: str,
    *,
    allow_self_compare: bool = False,
) -> tuple[str, str]:
    """Validate, normalise, and sort the two accessions lexicographically.

    `(A, B)` and `(B, A)` resolve to the same canonical pair so the cache
    holds exactly one JSON per genome pair regardless of request direction.
    """
    a = validate_accession(target_accession)
    b = validate_accession(query_accession)
    if a == b and not allow_self_compare:
        raise ValueError(
            f"Self-comparison rejected: target and query are both {a!r}. "
            "Pass allow_self_compare=True to override."
        )
    return tuple(sorted([a, b]))  # type: ignore[return-value]


def cache_key_for(canonical_a: str, canonical_b: str) -> str:
    """Stable flat filename component: `<a>__vs__<b>`.

    Assumes both inputs already came through `canonicalize_pair`, so the
    underscores and periods are filesystem-safe across darwin/linux.
    """
    return f"{canonical_a}__vs__{canonical_b}"


def _build_chromosomes(
    fasta_lengths: dict[str, int],
    chromosome_order: Sequence[str] | None = None,
) -> list[dict]:
    """Build the `chromosomes[]` block from a name→length mapping.

    `chromosome_order` lets callers override the iteration order when the
    natural FASTA order doesn't match the genome's biological order (e.g.
    sorting `chr1..chr22, chrX, chrY` instead of lexicographic). When
    omitted, falls back to insertion order of `fasta_lengths`.
    """
    if chromosome_order is None:
        names = list(fasta_lengths.keys())
    else:
        names = [n for n in chromosome_order if n in fasta_lengths]
        # Append any chromosomes present in the FASTA but missing from the
        # explicit order — usually unplaced contigs.
        for n in fasta_lengths:
            if n not in names:
                names.append(n)
    return [
        {"name": name, "length": int(fasta_lengths[name])}
        for name in names
    ]


def _coerce_alignment_record(
    rec: PafRecord,
    *,
    target_first: bool,
    index: int,
) -> dict:
    """Convert a `PafRecord` (target=first FASTA, query=second FASTA) into the
    canonical alignment shape. When `target_first` is False the caller is
    flipping the canonical assignment, so the PAF target/query labels swap
    accordingly. Coordinates are already 1-based inclusive at this point.
    """
    if target_first:
        target_chr   = rec.target_name
        target_start = rec.target_start
        target_end   = rec.target_end
        query_chr    = rec.query_name
        query_start  = rec.query_start
        query_end    = rec.query_end
    else:
        target_chr   = rec.query_name
        target_start = rec.query_start
        target_end   = rec.query_end
        query_chr    = rec.target_name
        query_start  = rec.target_start
        query_end    = rec.target_end

    return {
        "id": f"a{index}",
        "target": {"chr": target_chr, "start": target_start, "end": target_end},
        "query":  {"chr": query_chr,  "start": query_start,  "end": query_end},
        "strand": rec.strand,
        "pident": rec.pident,
        "length": target_end - target_start + 1,
        "score":  rec.matches,
    }


def build_alignments(
    paf_records: Iterable[PafRecord],
    *,
    target_first: bool,
    min_length: int = 0,
    min_identity: float | None = None,
) -> list[dict]:
    """Convert PAF records into `alignments[]`, filtered to ≥ `min_length` bp.

    `target_first` says which FASTA was passed as minimap2's *target* (first
    positional argument). When the canonical accession order doesn't match
    the order we ran minimap2 in, the caller flips this flag and PAF target/
    query columns are swapped so the JSON's `target` column matches the
    canonical first accession.
    """
    out: list[dict] = []
    idx = 0
    for rec in paf_records:
        aln_length = (rec.target_end - rec.target_start + 1) if target_first \
            else (rec.query_end - rec.query_start + 1)
        if aln_length < min_length:
            continue
        if min_identity is not None and rec.pident < min_identity:
            continue
        out.append(_coerce_alignment_record(rec, target_first=target_first, index=idx))
        idx += 1
    return out


# LOD thresholds (bp). Coarsest first, matching the schema convention. Each
# level re-aggregates from the alignment list independently — no level
# inherits from a previous one.
DEFAULT_LOD_THRESHOLDS = (10_000_000, 1_000_000, 100_000)


def _aggregate_lod_level(alignments: list[dict], min_length: int, level_index: int) -> list[dict]:
    """Build one LOD level by greedy chaining of collinear alignments on the
    same (target_chr, query_chr, strand) into synteny blocks.

    Two alignments are "collinear" for the purposes of this aggregation when
    they share chromosome pair and strand and their projected gap on both
    sides is below 2x the smaller alignment's length. This is intentionally
    rough — the schema treats LOD blocks as opaque ribbons, and producing
    one carefully-tuned bp-perfect synteny tree per genome pair is overkill
    when the renderer just needs *some* coarse representation.

    The `min_length` cutoff is applied *after* clustering — many small
    collinear HSPs can chain into one large synteny block, and filtering
    inputs first would throw away that signal.
    """
    by_key: dict[tuple[str, str, str], list[dict]] = {}
    for a in alignments:
        key = (a["target"]["chr"], a["query"]["chr"], a["strand"])
        by_key.setdefault(key, []).append(a)

    blocks: list[dict] = []
    for (t_chr, q_chr, strand), members in by_key.items():
        members.sort(key=lambda a: a["target"]["start"])
        cluster: list[dict] = []
        for a in members:
            if not cluster:
                cluster = [a]
                continue
            last = cluster[-1]
            t_gap = a["target"]["start"] - last["target"]["end"]
            q_gap = (a["query"]["start"] - last["query"]["end"]) if strand == "+" \
                else (last["query"]["start"] - a["query"]["end"])
            smallest = min(a["length"], last["length"])
            chainable = t_gap < 2 * smallest and q_gap < 2 * smallest
            if chainable:
                cluster.append(a)
            else:
                blocks.append(_collapse_cluster(cluster, t_chr, q_chr, strand,
                                                level_index, len(blocks)))
                cluster = [a]
        if cluster:
            blocks.append(_collapse_cluster(cluster, t_chr, q_chr, strand,
                                            level_index, len(blocks)))
    # Filter out blocks that ended up below the threshold after collapsing
    # (e.g. only one short alignment in the bucket).
    return [b for b in blocks if b["length"] >= min_length]


def _collapse_cluster(
    cluster: list[dict],
    target_chr: str,
    query_chr: str,
    strand: str,
    level_index: int,
    block_index: int,
) -> dict:
    t_start = min(a["target"]["start"] for a in cluster)
    t_end   = max(a["target"]["end"]   for a in cluster)
    q_start = min(a["query"]["start"]  for a in cluster)
    q_end   = max(a["query"]["end"]    for a in cluster)
    total_len = sum(a["length"] for a in cluster)
    weighted_pid = sum((a.get("pident") or 0.0) * a["length"] for a in cluster) / max(total_len, 1)
    return {
        "id": f"lod{level_index}-{block_index}",
        "target": {"chr": target_chr, "start": t_start, "end": t_end},
        "query":  {"chr": query_chr,  "start": q_start, "end": q_end},
        "strand": strand,
        "mean_pident": round(weighted_pid, 2),
        "member_count": len(cluster),
        "length": t_end - t_start + 1,
    }


def build_lod(alignments: list[dict],
              thresholds: Sequence[int] = DEFAULT_LOD_THRESHOLDS) -> list[dict]:
    """Build the `lod[]` array — one entry per threshold, coarsest first."""
    levels: list[dict] = []
    for i, min_len in enumerate(thresholds):
        blocks = _aggregate_lod_level(alignments, min_len, i)
        if blocks:
            levels.append({"min_length": min_len, "blocks": blocks})
    return levels


def build_comparative_json(
    *,
    canonical_pair: tuple[str, str],
    requested_pair: tuple[str, str],
    target_genome: dict,
    query_genome: dict,
    alignments: list[dict],
    lod: list[dict] | None = None,
    pipeline_parameters: dict | None = None,
    generator_version: str | None = None,
    layout: dict | None = None,
) -> dict:
    """Stitch the top-level `cgview-comparative-v1` JSON together.

    The caller is responsible for ensuring `target_genome.chromosomes[].name`
    matches every `alignments[i].target.chr` and same for query. This module
    doesn't cross-check those because the orchestrator already does it via
    `validate_payload()` after assembly.
    """
    params = {**DEFAULT_PIPELINE_PARAMETERS, **(pipeline_parameters or {})}
    return {
        "format": FORMAT_VERSION,
        "cache_key": cache_key_for(*canonical_pair),
        "source_accessions": {
            "canonical": list(canonical_pair),
            "requested": list(requested_pair),
        },
        "pipeline_parameters": params,
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "generator": {
            "service": "euglid-comparative-bioservice",
            "aligner": params.get("aligner", "minimap2"),
            "version": generator_version,
            "preset": params.get("preset", "asm10"),
        },
        "layout": {**DEFAULT_LAYOUT, **(layout or {})},
        "target": target_genome,
        "query":  query_genome,
        "alignments": alignments,
        "lod": lod or [],
    }


def validate_payload(payload: dict) -> None:
    """Schema sanity-check before writing the JSON to disk.

    Catches the obvious "the renderer will crash" cases:
      * chromosome names in alignments must exist in the matching genome,
      * coordinates must be in range,
      * `start <= end`,
      * `strand` is `"+"` or `"-"`.
    Raises ValueError on the first problem encountered.
    """
    if payload.get("format") != FORMAT_VERSION:
        raise ValueError(f"format must be {FORMAT_VERSION!r}, got {payload.get('format')!r}")

    target_chroms = {c["name"]: int(c["length"]) for c in payload["target"]["chromosomes"]}
    query_chroms  = {c["name"]: int(c["length"]) for c in payload["query"]["chromosomes"]}

    def _check_block(block: dict, where: str) -> None:
        strand = block.get("strand")
        if strand not in ("+", "-"):
            raise ValueError(f"{where}: strand must be '+' or '-', got {strand!r}")
        for side, lookup in (("target", target_chroms), ("query", query_chroms)):
            seg = block.get(side) or {}
            chr_name = seg.get("chr")
            start = seg.get("start")
            end = seg.get("end")
            if chr_name not in lookup:
                raise ValueError(f"{where}: {side} chromosome {chr_name!r} not in genome")
            if not (isinstance(start, int) and isinstance(end, int)):
                raise ValueError(f"{where}: {side} start/end must be ints; got {start!r}/{end!r}")
            if start < 1 or end < 1:
                raise ValueError(f"{where}: {side} coords must be 1-based ≥1; got {start}–{end}")
            if start > end:
                raise ValueError(f"{where}: {side} start ({start}) > end ({end})")
            if end > lookup[chr_name]:
                raise ValueError(
                    f"{where}: {side} end ({end}) exceeds chromosome length "
                    f"({lookup[chr_name]}) on {chr_name}"
                )

    for i, aln in enumerate(payload.get("alignments") or []):
        _check_block(aln, f"alignments[{i}]")
    for li, level in enumerate(payload.get("lod") or []):
        for bi, blk in enumerate(level.get("blocks") or []):
            _check_block(blk, f"lod[{li}].blocks[{bi}]")
    for bi, blk in enumerate((payload.get("gene_order") or {}).get("blocks") or []):
        _check_block(blk, f"gene_order.blocks[{bi}]")


def atomic_write_json(path: Path, payload: dict) -> None:
    """Write JSON atomically: write to `<path>.tmp` then rename.

    `os.rename` is atomic on POSIX (same filesystem), so concurrent readers
    either see the old file or the new one — never a half-written buffer.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False)
    tmp.replace(path)
    # Re-parse to confirm the file we wrote is valid JSON. Cheap insurance
    # against disk corruption / encoding bugs.
    with path.open("r", encoding="utf-8") as fh:
        json.load(fh)
