"""pext and LOFTEE: is the exon this variant hits actually expressed, and is the
loss of function real?

Two questions PVS1 turns on, and neither is answerable from the consequence call
alone. A nonsense variant in an exon nobody transcribes is not a null variant in
any meaningful sense, and a stop-gain in the last 50 bp escapes nonsense-mediated
decay. gnomAD publishes both judgements per allele:

**pext** (proportion expressed across transcripts) is the fraction of a gene's
expression that includes the base in question, averaged over GTEx tissues. Low
pext at a truncating variant is the ClinGen PVS1 decision tree's "exon is not
expressed" branch.

**LOFTEE** is gnomAD's own high-confidence / low-confidence call on whether a
predicted LoF is genuine, plus the flags explaining a downgrade — a single-exon
gene, a weak PhyloCSF score, an unlikely ORF. HC versus LC is the field clinical
pipelines gate PVS1 on.

The catalog is a tab-delimited projection, bgzipped and tabix-indexed, contigs
named `chr1`, one row per (chrom, pos, ref, alt, gene). A variant in overlapping
genes therefore has several rows; the most severe consequence wins, and the tie is
broken toward the row with a LOFTEE call, because that is the one PVS1 reads.

The per-tissue dictionary is deliberately not stored. It is 60 floats per allele
against a payload that already carries 85 fields, and the mean plus the single
highest-expressing tissue answers the question a reviewer actually asks.
"""
from __future__ import annotations

import json
import logging
import os
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .. import binaries
from .base import normalise_contig

log = logging.getLogger(__name__)

NULLS = {".", "", "NA", "NaN", "nan", "-"}

# Column order of the projection, which has no header line.
CHROM, POS, REF, ALT, GENE_ID, GENE_SYMBOL, CSQ, LOF, LOF_FLAGS, EXP_PROP, TISSUES = range(11)
COLUMN_COUNT = 11

# Consequence severity, most severe first, for choosing among overlapping genes.
# Only the classes that reach this catalog are listed; anything unlisted sorts
# last rather than being dropped.
SEVERITY = [
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "transcript_amplification", "inframe_insertion", "inframe_deletion",
    "missense_variant", "protein_altering_variant", "splice_region_variant",
    "incomplete_terminal_codon_variant", "start_retained_variant",
    "stop_retained_variant", "synonymous_variant",
]
SEVERITY_RANK = {name: index for index, name in enumerate(SEVERITY)}


class PextSource:
    name = "pext"
    fields = [
        "pext_mean", "pext_max_tissue", "pext_max_tissue_value",
        "pext_gene_symbol", "pext_gene_id", "pext_consequence",
        "pext_loftee", "pext_loftee_flags",
    ]

    def __init__(self, catalogs, workers: int | None = None):
        self.catalogs = catalogs
        self.workers = workers or int(os.environ.get("VARIANT_QUERY_WORKERS", 0)) \
            or max(1, min(8, (os.cpu_count() or 2) - 1))

    def available(self) -> tuple[bool, str]:
        status = next((s for s in self.catalogs.report() if s.name == self.name), None)
        if status is None:
            return False, "unknown source"
        if not status.available:
            return False, status.detail
        # Checked here rather than discovered inside a worker thread halfway
        # through a batch: a source that cannot run must say so before the caller
        # records its fields as looked-up-and-null.
        usable, detail = binaries.available("tabix")
        return (True, status.detail) if usable else (False, detail)

    def annotate(self, loci) -> dict:
        path = self.catalogs.pext_path()
        if not path or not Path(path).exists():
            return {}

        by_contig = defaultdict(list)
        for locus in loci:
            by_contig[normalise_contig(locus["chrom"])].append(locus)

        work = []
        for contig, group in by_contig.items():
            group.sort(key=lambda l: int(l["pos"]))
            work.extend(self._split(str(path), contig, group))
        if not work:
            return {}

        out: dict[object, dict] = {}
        if len(work) == 1:
            return self._query(*work[0])
        with ThreadPoolExecutor(max_workers=min(self.workers, len(work))) as pool:
            for future in as_completed([pool.submit(self._query, *chunk) for chunk in work]):
                out.update(future.result())
        return out

    MIN_CHUNK = 2_000

    def _split(self, path: str, contig: str, group: list) -> list:
        if len(group) <= self.MIN_CHUNK or self.workers <= 1:
            return [(path, contig, group)]
        size = max(self.MIN_CHUNK, -(-len(group) // self.workers))
        return [(path, contig, group[i:i + size]) for i in range(0, len(group), size)]

    def _query(self, path: str, contig: str, group: list) -> dict:
        # .regions, never .bed — htslib reads a two-column .bed as 0-based
        # half-open and would shift every lookup one base left.
        with tempfile.NamedTemporaryFile("w", suffix=".regions", delete=False) as fh:
            for locus in group:
                fh.write(f"{contig}\t{locus['pos']}\n")
            regions = fh.name

        try:
            proc = subprocess.run(
                [self._tabix(), "-R", regions, path],
                capture_output=True, text=True, check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(f"tabix failed on {contig}: {proc.stderr[-400:]}")
        finally:
            Path(regions).unlink(missing_ok=True)

        wanted = {
            (int(l["pos"]), str(l["ref"]).upper(), str(l["alt"]).upper()): l["key"]
            for l in group
        }

        rows_by_key: dict[object, list[list[str]]] = defaultdict(list)
        for line in proc.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) < COLUMN_COUNT:
                continue
            key = wanted.get((int(cols[POS]), cols[REF].upper(), cols[ALT].upper()))
            if key is None:
                continue
            rows_by_key[key].append(cols)

        return {key: self._payload(rows) for key, rows in rows_by_key.items() if rows}

    # One allele, several rows — different genes, or different transcripts of one
    # gene. Ranked by consequence severity, then by expression, then by carrying a
    # LOFTEE verdict at all.
    #
    # Expression is the tie-break that matters, and it is not cosmetic. 2.0% of
    # alleles with a LOFTEE call carry both an HC and an LC row: LOFTEE annotates
    # per transcript, and it downgrades on the isoform where the exon is barely
    # used. chr1:943335 C>A in SAMD11 is the shape of it — HC at pext 0.85 on one
    # transcript, LC at pext 0.07 on another. Choosing by file order, as this did,
    # decided PVS1 for those variants by accident.
    #
    # Reading LOFTEE at the best-expressed transcript is the choice that means
    # something: that is the isoform the gene actually makes. It also composes
    # with the pext gate in AcmgEvidence — if even the best-expressed transcript
    # is barely transcribed, PVS1 declines there instead.
    def _payload(self, rows: list[list[str]]) -> dict:
        best = min(rows, key=lambda cols: (
            SEVERITY_RANK.get(cols[CSQ], len(SEVERITY)),
            -(_float(cols[EXP_PROP]) if _float(cols[EXP_PROP]) is not None else float("-inf")),
            0 if cols[LOF] not in NULLS else 1,
        ))

        payload: dict = {}
        _put(payload, "pext_gene_symbol", best[GENE_SYMBOL])
        _put(payload, "pext_gene_id", best[GENE_ID])
        _put(payload, "pext_consequence", best[CSQ])
        _put(payload, "pext_loftee", best[LOF])
        _put(payload, "pext_loftee_flags", best[LOF_FLAGS])

        mean = _float(best[EXP_PROP])
        if mean is not None:
            payload["pext_mean"] = mean

        tissue, value = _max_tissue(best[TISSUES])
        if tissue is not None:
            payload["pext_max_tissue"] = tissue
            payload["pext_max_tissue_value"] = value
        return payload

    @staticmethod
    def _tabix() -> str:
        return binaries.resolve("tabix")


def _put(payload: dict, key: str, raw: str) -> None:
    if raw not in NULLS:
        payload[key] = raw


def _float(raw: str) -> float | None:
    if raw in NULLS:
        return None
    try:
        return float(raw)
    except ValueError:
        return None


# The tissue column is a JSON object, empty as `{}` for most alleles. Reported as
# one name and one number rather than stored whole: 60 floats per allele would
# roughly double the payload to answer a question — "where is this expressed" —
# that a single highest tissue answers.
def _max_tissue(raw: str) -> tuple[str | None, float | None]:
    if raw in NULLS or raw == "{}":
        return None, None
    try:
        tissues = json.loads(raw)
    except (ValueError, TypeError):
        return None, None
    if not isinstance(tissues, dict) or not tissues:
        return None, None

    numeric = {name: value for name, value in tissues.items() if isinstance(value, (int, float))}
    if not numeric:
        return None, None
    # max() over dict items breaks ties by insertion order, which varies between
    # releases; sorting by name keeps the reported tissue stable across runs.
    name = max(sorted(numeric), key=lambda key: numeric[key])
    return name, float(numeric[name])
