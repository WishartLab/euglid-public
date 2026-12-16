"""Distance from a position to the nearest exon boundary, read out of ANNOVAR's
own refGene table.

Why this exists. ANNOVAR reports a splicing variant's offset inside the HGVS
fragment — `ATP13A2(NM_022089.4:exon19:c.2126+12T>C)` — but only on the *intronic*
side of the junction. An exonic variant near a junction is typed `exonic;splicing`
with a detail column of exactly `ATP13A2;ATP13A2`: the gene name twice, no
transcript, no offset. Verified against the ANNOVAR in this pipeline on hg38.

That is the half `newgs_snv` pass 3 needs. Its synonymous branch asks for a
synonymous SNV within 15 bp of a junction, and a synonymous SNV is by definition
exonic — so every variant the branch was written for arrives with no distance at
all, and no threshold change alone can fix it. Computing it from the same table
ANNOVAR annotated against keeps the number consistent with the call it explains.

The convention is ANNOVAR's own, established by bisecting a real exon rather than
assumed: the base immediately inside the exon and the base immediately outside it
are both at distance 1, and `--splicing_threshold N` admits 1..N on either side.
"""
from __future__ import annotations

import threading
from pathlib import Path

# refGene as ANNOVAR ships it: a UCSC dump with the leading `bin` column, so every
# index is one past what UCSC's own schema documents.
COL_CHROM = 2
COL_EXON_STARTS = 9     # 0-based, half-open — UCSC's convention
COL_EXON_ENDS = 10      # 1-based inclusive
COL_GENE = 12           # name2, the gene symbol ANNOVAR reports


def distance_to_span(start: int, end: int, pos: int) -> int:
    """Bases between `pos` and the nearer edge of the 1-based inclusive span.

    Both the base just inside and the base just outside are 1, which is what makes
    this comparable with the `+n`/`-n` offset ANNOVAR writes for the intronic side.
    """
    if pos < start:
        return start - pos
    if pos > end:
        return pos - end
    return min(pos - start + 1, end - pos + 1)


class ExonEdges:
    """Exon spans for named genes, loaded on demand and kept for the process.

    Scoped to the genes actually asked about. The table is 25 MB and holds every
    transcript in the genome; a batch touches a few hundred genes, and holding
    only those keeps one scan's worth of work out of every later batch without
    parking the whole of refGene in memory.
    """

    def __init__(self, refgene_path) -> None:
        self.path = Path(refgene_path)
        self._exons: dict[str, list[tuple[str, int, int]]] = {}
        # Two HTTP requests can annotate concurrently against the one memoized
        # source instance. Without this both would scan the file to reach the same
        # answer; the lock costs nothing on the warm path, which is every call
        # after the first for a given gene.
        self._lock = threading.Lock()

    def warm(self, genes) -> None:
        """Load every gene not already held, in one pass. Raises OSError if the
        table cannot be read — the caller decides whether that is fatal."""
        missing = {g for g in genes if g and g not in self._exons}
        if not missing:
            return

        with self._lock:
            missing = {g for g in missing if g not in self._exons}
            if not missing:
                return

            found: dict[str, list[tuple[str, int, int]]] = {g: [] for g in missing}
            with self.path.open() as handle:
                for line in handle:
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) <= COL_GENE or cols[COL_GENE] not in found:
                        continue
                    chrom = cols[COL_CHROM]
                    starts = _ints(cols[COL_EXON_STARTS])
                    ends = _ints(cols[COL_EXON_ENDS])
                    found[cols[COL_GENE]].extend(
                        # +1 turns UCSC's 0-based half-open start into the 1-based
                        # inclusive span a VCF position lives in.
                        (chrom, start + 1, end) for start, end in zip(starts, ends)
                    )
            # A gene with no row is cached empty on purpose, so a gene ANNOVAR
            # names but refGene does not carry costs one scan rather than one per
            # batch for the life of the process.
            self._exons.update({g: sorted(set(spans)) for g, spans in found.items()})

    def distance(self, chrom: str, start: int, end: int, genes) -> int | None:
        """Nearest exon edge to a variant spanning [start, end], across every
        transcript of every named gene on `chrom`.

        The minimum across transcripts, because that is the rule ANNOVAR applied
        when it typed the variant splicing: one transcript putting it in range is
        enough. Both endpoints are measured so an indel that reaches a junction is
        scored by the end that reaches it.
        """
        best = None
        for gene in genes:
            for exon_chrom, exon_start, exon_end in self._exons.get(gene, ()):
                if exon_chrom != chrom:
                    continue
                for pos in {start, end}:
                    found = distance_to_span(exon_start, exon_end, pos)
                    if best is None or found < best:
                        best = found
        return best


def _ints(field: str) -> list[int]:
    return [int(part) for part in field.strip().rstrip(",").split(",") if part]
