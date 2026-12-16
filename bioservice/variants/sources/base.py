"""What every annotation source must provide.

A source answers one question — "what does this catalog know about these loci?" —
and answers it for a whole batch at once. It returns {key: {field: value}} and
writes nothing; all merging happens in annotate.py so one source cannot corrupt
another's output.

The `fields` list is declared up front and is not derived from whatever a
particular batch happened to match. That matters: the caller records fields a
source could not supply as *unavailable* rather than null, and only a declared list
makes that possible. A source that reported only the fields it happened to find
would make "we looked and found nothing" indistinguishable from "we never looked".
"""
from __future__ import annotations

from typing import Iterable, Protocol


class Locus(Protocol):
    key: object
    chrom: str
    pos: int
    ref: str
    alt: str
    # Only a copy-number source reads these, and only a caller that models spans
    # sends them. Absent means "not stated", which StructuralSource treats as
    # "not a CNV query" rather than guessing an end from the ref length -- for a
    # symbolic <DEL> the ref is one base and the guess would be a 1 bp deletion.
    end_pos: int | None
    variant_class: str | None


class Source(Protocol):
    name: str
    fields: list[str]

    def available(self) -> tuple[bool, str]:
        """(usable, human-readable detail). Detail explains the failure when not."""

    def annotate(self, loci: Iterable[dict]) -> dict[object, dict]:
        """{key: {field: value}} for loci this source knows about. Loci with no
        match are simply absent — that is a normal outcome, not an error."""


def normalise_contig(chrom: str, style: str = "chr") -> str:
    """Contig naming round-trips between three conventions in this pipeline:
    `chr1` (gnomAD, ANNOVAR), `1` (dbNSFP, ClinVar) and `NC_000001.11` (RefSeq).
    Getting it wrong yields zero matches rather than an error, which is the kind of
    failure that looks like "this variant is novel"."""
    c = str(chrom).strip()
    if c.startswith("NC_"):
        # NC_000001.11 -> 1 ; NC_000023 -> X ; NC_000024 -> Y ; NC_012920 -> M
        num = c.split(".")[0].removeprefix("NC_").lstrip("0") or "0"
        c = {"23": "X", "24": "Y", "12920": "M"}.get(num, num)
    c = c.removeprefix("chr")
    if c in ("MT", "M"):
        c = "M"
    return f"chr{c}" if style == "chr" else c
