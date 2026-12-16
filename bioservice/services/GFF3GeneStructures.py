"""GFF3 feature-graph parser producing per-transcript exon/CDS structures.

The reference-genome pipeline mines the NCBI GFF3 for gene IDs only
(`GeneDataUniProt.extractGeneIDs`) and then flattens each CDS/rRNA/tRNA row into
a single location, so exon boundaries, phase and UTRs never reach Postgres. This
module keeps the graph instead: it walks `ID`/`Parent` to assemble
gene -> transcript -> (exon, CDS) and emits one NDJSON record per transcript for
`TranscriptArtifactIngester` on the Rails side.

Design notes
------------
* NCBI GFF3 is grouped by `seqid`, and a gene's children follow it. We exploit
  that to flush completed contigs as we stream, so peak memory is bounded by the
  largest chromosome rather than the whole annotation (human: ~150k exons for
  chr1, not ~1.6M for the genome). A `seqid` that reappears after being flushed
  is counted in `ParseStats.reopened_contigs` and still parsed correctly — it is
  reported, never silently dropped.
* Coordinates stay 1-based inclusive, exactly as GFF3 gives them, because that
  is what CGView's `Feature.locations` expects.
* Attribute values are percent-decoded per the GFF3 spec. Multi-value
  attributes (`Parent`, `Dbxref`, `tag`) are split on `,` *before* decoding, so
  an escaped `%2C` inside one value never splits it.
* Gene-level rows are `gene` and `pseudogene`. Rather than whitelisting
  transcript types (NCBI uses mRNA, tRNA, ncRNA, transcript, antisense_RNA,
  snoRNA, SRP_RNA, telomerase_RNA, V_gene_segment, ...), anything parented to a
  gene that is not a known sub-transcript part is treated as transcript-like.
  This follows `docs/NCBI_REFERENCE_DATA.md`: do not assume every coding model
  contains an `mRNA` row.
"""
from __future__ import annotations

import gzip
import logging
from dataclasses import dataclass, field
from typing import Callable, Iterable, Iterator, Mapping
from urllib.parse import unquote

logger = logging.getLogger(__name__)

# Rows that describe a gene locus.
GENE_TYPES = frozenset({"gene", "pseudogene"})

# Rows that are *parts of* a transcript, never transcripts themselves. Anything
# else whose Parent is a gene counts as transcript-like.
TRANSCRIPT_PART_TYPES = frozenset({
    "exon", "CDS", "intron", "start_codon", "stop_codon",
    "five_prime_UTR", "three_prime_UTR", "UTR",
})

# Fast path only: high-volume non-genic types we can reject before parsing
# attributes. This list is NOT what keeps non-genic rows out of the gene model —
# the "no Parent means not a gene model" rule below does that. NCBI keeps adding
# functional-element types (human GRCh38 alone carries ~290k biological_region /
# enhancer / silencer / promoter rows), so enumerating them is a losing game.
SKIP_TYPES = frozenset({
    "region", "centromere", "telomere", "origin_of_replication",
    "long_terminal_repeat", "mobile_genetic_element", "regulatory_region",
    "sequence_feature", "repeat_region", "direct_repeat", "match",
    "cDNA_match", "D_loop", "chromosome_breakpoint",
})

# Preference order for the one transcript drawn on the map per gene. Human
# RefSeq carries `tag=MANE Select` / `tag=RefSeq Select`; most other organisms
# carry neither, so the length rules below decide.
_SELECT_TAGS = ("MANE Select", "RefSeq Select")

# `gene_biotype` -> the family a locus is drawn and filtered by. The keys are
# the complete vocabulary observed across the 876 built genomes (a
# `SELECT DISTINCT gene_biotype FROM transcripts` on production, 2026-09-18);
# anything new NCBI invents falls through `biotype_family` to OTHER_RNA rather
# than disappearing, and any `*_pseudogene` is a pseudogene whatever its stem.
BIOTYPE_FAMILIES: dict[str, str] = {
    "protein_coding": "PROTEIN_CODING",
    "lncRNA": "LNCRNA",
    "pseudogene": "PSEUDOGENE",
    "transcribed_pseudogene": "PSEUDOGENE",
    # Small / structural RNAs.
    "tRNA": "SMALL_RNA",
    "rRNA": "SMALL_RNA",
    "snoRNA": "SMALL_RNA",
    "snRNA": "SMALL_RNA",
    "scRNA": "SMALL_RNA",
    "scaRNA": "SMALL_RNA",
    "miRNA": "SMALL_RNA",
    "piRNA": "SMALL_RNA",
    "guide_RNA": "SMALL_RNA",
    "antisense_RNA": "SMALL_RNA",
    "SRP_RNA": "SMALL_RNA",
    "RNase_P_RNA": "SMALL_RNA",
    "RNase_MRP_RNA": "SMALL_RNA",
    "telomerase_RNA": "SMALL_RNA",
    "vault_RNA": "SMALL_RNA",
    "Y_RNA": "SMALL_RNA",
    # Immunoglobulin / T-cell receptor loci.
    "V_segment": "IG_TCR",
    "D_segment": "IG_TCR",
    "J_segment": "IG_TCR",
    "C_region": "IG_TCR",
    "segment": "IG_TCR",
    # Everything NCBI leaves generic.
    "ncRNA": "OTHER_RNA",
    "misc_RNA": "OTHER_RNA",
    "other": "OTHER_RNA",
}

# Every family a locus can land in, in the order they are drawn.
GENE_FAMILIES = ("PROTEIN_CODING", "LNCRNA", "SMALL_RNA", "PSEUDOGENE", "IG_TCR", "OTHER_RNA")


def biotype_family(biotype: str | None) -> str:
    """The drawing/filtering family for a `gene_biotype`.

    Unknown biotypes are OTHER_RNA, never dropped: the vocabulary grows between
    RefSeq releases and a locus with an unfamiliar label is still a locus. The
    `*_pseudogene` check comes first because NCBI qualifies the stem
    (`V_segment_pseudogene`, `tRNA_pseudogene`, `rRNA_pseudogene`), and a
    pseudogene belongs with the pseudogenes however it is qualified.
    """
    if not biotype:
        return "OTHER_RNA"
    if biotype.endswith("_pseudogene") or biotype == "pseudogene":
        return "PSEUDOGENE"
    return BIOTYPE_FAMILIES.get(biotype, "OTHER_RNA")


@dataclass
class ParseStats:
    """Counts surfaced to the pipeline log and the job record."""
    genes: int = 0
    # Gene loci handed to `gene_cb`. Equals `genes` minus those on a filtered
    # seqid; the gap is what the map loses to unplaced scaffolds.
    gene_loci: int = 0
    transcripts: int = 0
    exons: int = 0
    cds_rows: int = 0
    malformed_lines: int = 0
    orphan_transcripts: int = 0
    orphan_parts: int = 0
    implicit_transcripts: int = 0
    # Rows with no Parent at all: RefSeq functional elements rather than gene
    # models. Expected and skipped, kept separate from real orphans.
    non_genic_rows: int = 0
    # Rows that resolved to a gene but carry no exon and no CDS child, so there
    # is no structure to store: RefSeq attaches regulatory features this way
    # (human has three `enhancer` rows parented to gene-IGH).
    structureless_rows: int = 0
    unknown_seqids: dict[str, int] = field(default_factory=dict)
    reopened_contigs: int = 0
    # Genes whose representative is the transcript `preferred_transcripts`
    # named although the GFF3 does not tag it MANE Select.
    preferred_untagged: int = 0

    def as_dict(self) -> dict:
        return {
            "genes": self.genes,
            "gene_loci": self.gene_loci,
            "transcripts": self.transcripts,
            "exons": self.exons,
            "cds_rows": self.cds_rows,
            "malformed_lines": self.malformed_lines,
            "orphan_transcripts": self.orphan_transcripts,
            "orphan_parts": self.orphan_parts,
            "implicit_transcripts": self.implicit_transcripts,
            "non_genic_rows": self.non_genic_rows,
            "structureless_rows": self.structureless_rows,
            "reopened_contigs": self.reopened_contigs,
            "preferred_untagged": self.preferred_untagged,
            "unknown_seqid_count": len(self.unknown_seqids),
            # Bounded sample so a pathological assembly can't blow up the log.
            "unknown_seqids": dict(list(self.unknown_seqids.items())[:20]),
        }


def parse_attributes(raw: str) -> dict[str, str]:
    """Parse a GFF3 column-9 attribute string into a decoded dict.

    Splitting on `;` then the *first* `=` is correct per spec: both characters
    must be percent-encoded inside a value. Values are decoded afterwards, so a
    `%3B` in a Note never terminates the attribute early.
    """
    attrs: dict[str, str] = {}
    for chunk in raw.split(";"):
        if not chunk or "=" not in chunk:
            continue
        key, _, value = chunk.partition("=")
        key = key.strip()
        if key:
            attrs[key] = unquote(value)
    return attrs


def parse_multi_attribute(raw: str) -> list[str]:
    """Split a multi-value GFF3 attribute, decoding each element separately.

    `Parent`, `Dbxref` and `tag` are comma-separated lists. The split happens on
    the still-encoded string so an escaped comma inside one value survives.
    """
    if not raw:
        return []
    return [unquote(part) for part in raw.split(",") if part]


def _gene_id_from_dbxref(raw: str) -> str | None:
    """Pull the stable NCBI GeneID out of `Dbxref=GeneID:851203,SGD:...`.

    `Dbxref` is the stable biological link; the GFF `ID` is not stable across
    annotation releases.
    """
    return _xrefs_from_dbxref(raw).get("GeneID")


def _xrefs_from_dbxref(raw: str) -> dict[str, str]:
    """Every cross-reference on a row, as `{database: id}`.

    `Dbxref=GeneID:851203,SGD:S000002365` is the only place the model-organism
    databases, HGNC, MIM and Ensembl appear in an NCBI GFF3, and the gene card
    has nothing to link to without them. Values keep everything after the first
    colon, so `MIM:604213` and an Ensembl id with its own colons both survive;
    a repeated database keeps its first value, which is how NCBI orders the
    primary one. Malformed entries (no colon, empty id) are skipped rather than
    stored as noise.
    """
    xrefs: dict[str, str] = {}
    for xref in parse_multi_attribute(raw):
        db, sep, value = xref.partition(":")
        if not sep:
            continue
        db = db.strip()
        value = value.strip()
        if db and value:
            xrefs.setdefault(db, value)
    return xrefs


def _orientation(strand: str) -> str:
    """GFF3 strand -> the `plus`/`minus` vocabulary the genes table already uses."""
    return "minus" if strand == "-" else "plus"


def _open_gff(path: str):
    """Open a plain or gzipped GFF3 as text."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def _merge_ranges(ranges: list[list[int]]) -> list[list[int]]:
    """Sort and union overlapping/adjacent ranges.

    Multipart CDS rows sharing one `ID` can overlap legitimately (ribosomal
    slippage), and a transcript's exon rows can be emitted out of order. CGView
    requires locations in ascending order, so normalise here.
    """
    if not ranges:
        return []
    ordered = sorted(ranges, key=lambda r: (r[0], r[1]))
    merged = [list(ordered[0])]
    for start, stop in ordered[1:]:
        last = merged[-1]
        if start <= last[1] + 1:
            if stop > last[1]:
                last[1] = stop
        else:
            merged.append([start, stop])
    return merged


def _subtract_ranges(outer: list[list[int]], inner: list[list[int]]) -> list[list[int]]:
    """Return `outer` minus `inner` — used to derive UTRs from exons and CDS."""
    if not inner:
        return [list(r) for r in outer]
    result: list[list[int]] = []
    for start, stop in outer:
        cursor = start
        for cds_start, cds_stop in inner:
            if cds_stop < cursor or cds_start > stop:
                continue
            if cds_start > cursor:
                result.append([cursor, min(cds_start - 1, stop)])
            cursor = max(cursor, cds_stop + 1)
            if cursor > stop:
                break
        if cursor <= stop:
            result.append([cursor, stop])
    return [r for r in result if r[0] <= r[1]]


class _Gene:
    __slots__ = ("gff_id", "ncbi_gene_id", "xrefs", "symbol", "name", "locus_tag",
                 "biotype", "seqid", "start", "stop", "orientation", "description",
                 "synonyms", "pseudo", "partial", "transcripts")

    def __init__(self, gff_id: str, attrs: dict[str, str], seqid: str,
                 start: int, stop: int, strand: str, feature_type: str):
        self.gff_id = gff_id
        self.xrefs = _xrefs_from_dbxref(attrs.get("Dbxref", ""))
        self.ncbi_gene_id = self.xrefs.get("GeneID")
        self.symbol = attrs.get("gene") or attrs.get("Name")
        self.name = attrs.get("Name")
        self.locus_tag = attrs.get("locus_tag")
        self.biotype = attrs.get("gene_biotype") or (
            "pseudogene" if feature_type == "pseudogene" else None
        )
        self.seqid = seqid
        self.start = start
        self.stop = stop
        self.orientation = _orientation(strand)
        self.description = attrs.get("description") or attrs.get("Note")
        self.synonyms = parse_multi_attribute(attrs.get("gene_synonym", ""))
        self.pseudo = attrs.get("pseudo") == "true" or feature_type == "pseudogene"
        self.partial = attrs.get("partial") == "true"
        self.transcripts: list[_Transcript] = []


class _Transcript:
    __slots__ = ("gff_id", "feature_type", "seqid", "start", "stop", "orientation",
                 "transcript_accession", "protein_accession", "product", "biotype",
                 "pseudo", "partial", "tags", "exons", "cds", "cds_phases",
                 "transl_table", "note", "implicit")

    def __init__(self, gff_id: str, attrs: dict[str, str], seqid: str,
                 start: int, stop: int, strand: str, feature_type: str,
                 implicit: bool = False):
        self.gff_id = gff_id
        self.feature_type = feature_type
        self.seqid = seqid
        self.start = start
        self.stop = stop
        self.orientation = _orientation(strand)
        # `transcript_id` is the stable accession; fall back to Name then the
        # GFF ID, which is release-specific but better than nothing.
        self.transcript_accession = attrs.get("transcript_id") or attrs.get("Name")
        self.protein_accession = attrs.get("protein_id")
        self.product = attrs.get("product")
        self.biotype = attrs.get("gbkey")
        self.pseudo = attrs.get("pseudo") == "true"
        self.partial = attrs.get("partial") == "true"
        self.tags = parse_multi_attribute(attrs.get("tag", ""))
        self.note = attrs.get("Note")
        self.implicit = implicit
        self.exons: list[list[int]] = []
        self.cds: list[list[int]] = []
        self.cds_phases: list[int] = []
        # NCBI genetic code id from the CDS rows (`transl_table=2` on
        # mitochondrial CDS). None when the rows do not say, i.e. standard.
        self.transl_table: int | None = None


def _transl_table(attrs: dict[str, str]) -> int | None:
    try:
        return int(attrs["transl_table"])
    except (KeyError, ValueError):
        return None


def _select_representative(gene: _Gene, preferred: Mapping[str, str] | None = None) -> str | None:
    """Pick the transcript drawn on the map for this gene.

    The transcript `preferred` names for the gene's GeneID when the gene has
    it (MANE Select from MANE's own release, `tools/MANEService.py`; the GFF3
    leaves the tag off where GRCh38 differs from the transcript), then MANE
    Select, then RefSeq Select, then the longest CDS, then the longest exon
    span. Accession versions are ignored. Every isoform is still persisted;
    this only marks which one the viewer shows by default.
    """
    if not gene.transcripts:
        return None

    named = preferred.get(gene.ncbi_gene_id) if preferred and gene.ncbi_gene_id else None
    if named:
        stem = named.split(".")[0]
        for tx in gene.transcripts:
            if tx.transcript_accession and tx.transcript_accession.split(".")[0] == stem:
                return tx.gff_id

    for wanted in _SELECT_TAGS:
        for tx in gene.transcripts:
            if any(tag == wanted for tag in tx.tags):
                return tx.gff_id

    def cds_length(tx: _Transcript) -> int:
        return sum(stop - start + 1 for start, stop in tx.cds)

    def exon_length(tx: _Transcript) -> int:
        return sum(stop - start + 1 for start, stop in tx.exons)

    best = max(
        gene.transcripts,
        # Tie-break on the accession so the choice is stable across rebuilds
        # rather than depending on file order.
        key=lambda tx: (cds_length(tx), exon_length(tx),
                        tx.transcript_accession or tx.gff_id),
    )
    return best.gff_id


def _preferred_untagged(gene: _Gene, representative_id: str | None,
                        preferred: Mapping[str, str] | None) -> bool:
    """Whether the representative is `preferred`'s transcript and the GFF3
    did not tag it MANE Select: what the preference changed."""
    named = preferred.get(gene.ncbi_gene_id) if preferred and gene.ncbi_gene_id else None
    chosen = next((tx for tx in gene.transcripts if tx.gff_id == representative_id), None)
    return bool(named and chosen and chosen.transcript_accession
                and chosen.transcript_accession.split(".")[0] == named.split(".")[0]
                and "MANE Select" not in chosen.tags)


def _gene_locus_record(gene: _Gene, representative: "_Transcript | None",
                       transcripts: list["_Transcript"]) -> dict:
    """One record per GFF gene/pseudogene locus, for `genes` and the map.

    This is the unit the map should draw: the locus is what NCBI counts in
    `annotation_info.stats.gene_counts`, and it exists whether or not the locus
    has a transcript with structure (a pseudogene often has only exons, and a
    few loci have no children at all). `representative` supplies the accessions
    and product for the gene card; it is None when nothing structured was
    found, and the first transcript-like child is used instead so a tRNA still
    names its product.
    """
    source = representative or (transcripts[0] if transcripts else None)
    return {
        "chromosome_accession": gene.seqid,
        "gene_gff_id": gene.gff_id,
        "ncbi_gene_id": gene.ncbi_gene_id,
        "symbol": gene.symbol,
        "name": gene.name,
        "locus_tag": gene.locus_tag,
        "biotype": gene.biotype,
        "biotype_family": biotype_family(gene.biotype),
        "start": gene.start,
        "stop": gene.stop,
        "orientation": gene.orientation,
        "pseudo": gene.pseudo,
        "partial": gene.partial,
        "description": gene.description,
        "synonyms": gene.synonyms,
        "xrefs": gene.xrefs,
        "transcript_count": len(transcripts),
        "transcript_accession": source.transcript_accession if source else None,
        "protein_accession": source.protein_accession if source else None,
        "product": source.product if source else None,
        "feature_type": source.feature_type if source else None,
    }


def _transcript_record(gene: _Gene, tx: _Transcript, representative_id: str | None) -> dict:
    """Flatten one gene/transcript pair into the NDJSON record Rails ingests."""
    exons = _merge_ranges(tx.exons)
    cds = _merge_ranges(tx.cds)

    # A transcript with no exon rows is still a real transcript (NCBI omits the
    # exon row for some single-exon models); fall back to its CDS. Callers
    # guarantee at least one of the two is present.
    if not exons:
        exons = cds

    utrs = _subtract_ranges(exons, cds) if cds else []
    coding_start = cds[0][0] if cds else None
    coding_stop = cds[-1][1] if cds else None
    if tx.orientation == "minus":
        utr5 = [r for r in utrs if coding_stop is not None and r[0] > coding_stop]
        utr3 = [r for r in utrs if coding_start is not None and r[1] < coding_start]
    else:
        utr5 = [r for r in utrs if coding_start is not None and r[1] < coding_start]
        utr3 = [r for r in utrs if coding_stop is not None and r[0] > coding_stop]

    return {
        "chromosome_accession": tx.seqid,
        "transcript_accession": tx.transcript_accession,
        "transcript_gff_id": tx.gff_id,
        "protein_accession": tx.protein_accession,
        "gene_gff_id": gene.gff_id,
        "ncbi_gene_id": gene.ncbi_gene_id,
        "gene_symbol": gene.symbol,
        "gene_name": gene.name,
        "locus_tag": gene.locus_tag,
        "gene_biotype": gene.biotype,
        "gene_start": gene.start,
        "gene_stop": gene.stop,
        "feature_type": tx.feature_type,
        "product": tx.product,
        "start": exons[0][0],
        "stop": exons[-1][1],
        "orientation": tx.orientation,
        "exons": exons,
        "exon_count": len(exons),
        "cds": cds,
        "cds_phases": tx.cds_phases,
        "transl_table": tx.transl_table,
        "utr5": utr5,
        "utr3": utr3,
        "coding_start": coding_start,
        "coding_stop": coding_stop,
        "pseudo": tx.pseudo or gene.pseudo,
        "partial": tx.partial or gene.partial,
        "tags": tx.tags,
        "is_representative": tx.gff_id == representative_id,
        "implicit_transcript": tx.implicit,
    }


def iter_gene_structures(
    gff_path: str,
    valid_seqids: Iterable[str] | None = None,
    progress_cb: Callable[[int], None] | None = None,
    stats: ParseStats | None = None,
    gene_cb: Callable[[dict], None] | None = None,
    preferred_transcripts: Mapping[str, str] | None = None,
) -> Iterator[tuple[dict, ParseStats]]:
    """Stream transcript records out of an NCBI GFF3.

    Yields `(record, stats)` per transcript, where `stats` is the same mutating
    `ParseStats` instance throughout — read it after the iterator is exhausted.

    Args:
        gff_path: path to `genomic.gff` (plain or `.gz`).
        valid_seqids: sequence accessions that exist as CGView contigs. Features
            on any other seqid are counted in `stats.unknown_seqids` and skipped,
            mirroring `getGeneData`'s valid-chromosome filter so we never emit a
            transcript pointing at a contig the viewer doesn't have.
        progress_cb: called with the running line count every 500k lines.
        stats: pass a `ParseStats` you own to read the counts even when no
            record is yielded. Without it, a parse that produces zero
            transcripts — every seqid filtered out, an annotation of nothing but
            orphans — gives the caller no way to see why.
        gene_cb: called once per gene/pseudogene **locus** with a
            `_gene_locus_record`, as each contig is flushed. Every locus is
            reported, including those whose transcripts carry no structure and
            those with no children at all — they are real genes, they are in
            NCBI's gene counts, and the map is meant to draw them. Taking them
            from this pass rather than a second one is the whole point: the
            GFF3 is downloaded and walked once.
        preferred_transcripts: GeneID -> the transcript accession to take as the
            gene's representative when the gene has it, ahead of the GFF3's
            tags. The gene-records pass gives MANE Select here for GRCh38.
    """
    stats = stats if stats is not None else ParseStats()
    valid = set(valid_seqids) if valid_seqids else None

    genes: dict[str, _Gene] = {}
    transcripts: dict[str, _Transcript] = {}
    # Transcript GFF id -> owning gene. NCBI nests mature products inside a
    # primary transcript (gene -> primary_transcript -> miRNA -> exon), so a
    # transcript-like row's Parent is not always a gene; without this the whole
    # miRNA layer and its exons are dropped as orphans.
    transcript_gene: dict[str, _Gene] = {}
    # Transcript rows can precede their parts but parts can also arrive before
    # we've seen the transcript in a non-canonically-sorted file; buffer those.
    pending_parts: dict[str, list[tuple[str, int, int, str, int | None]]] = {}
    current_seqid: str | None = None
    flushed_seqids: set[str] = set()

    def flush() -> Iterator[dict]:
        for gene in genes.values():
            # A transcript with neither an exon nor a CDS row has no structure,
            # which is all the `transcripts` table exists to hold. RefSeq
            # parents regulatory features to genes this way, so keeping them
            # would file an `enhancer` as a transcript. Dropped before
            # representative selection so one can never be chosen as the gene's
            # isoform. The *locus* is still reported either way.
            all_transcripts = gene.transcripts
            structured = [tx for tx in all_transcripts if tx.exons or tx.cds]
            stats.structureless_rows += len(all_transcripts) - len(structured)

            representative_id = None
            if structured:
                gene.transcripts = structured
                representative_id = _select_representative(gene, preferred_transcripts)
                if _preferred_untagged(gene, representative_id, preferred_transcripts):
                    stats.preferred_untagged += 1

            if gene_cb is not None:
                representative = next(
                    (tx for tx in structured if tx.gff_id == representative_id), None
                )
                gene_cb(_gene_locus_record(gene, representative, all_transcripts))
                stats.gene_loci += 1

            if not structured:
                continue
            for tx in structured:
                yield _transcript_record(gene, tx, representative_id)
        # Parts still waiting on a parent when the contig closes never resolve.
        stats.orphan_parts += sum(len(v) for v in pending_parts.values())
        genes.clear()
        transcripts.clear()
        transcript_gene.clear()
        pending_parts.clear()

    with _open_gff(gff_path) as handle:
        for line_no, line in enumerate(handle, 1):
            if progress_cb and line_no % 500_000 == 0:
                progress_cb(line_no)

            if not line or line[0] == "#":
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                stats.malformed_lines += 1
                continue

            seqid, _source, ftype, start_s, stop_s, _score, strand, phase_s, raw_attrs = parts[:9]

            if ftype in SKIP_TYPES:
                continue

            if seqid != current_seqid:
                if current_seqid is not None:
                    yield from ((rec, stats) for rec in flush())
                    flushed_seqids.add(current_seqid)
                if seqid in flushed_seqids:
                    # Interleaved seqids: report it, keep parsing correctly.
                    stats.reopened_contigs += 1
                current_seqid = seqid

            if valid is not None and seqid not in valid:
                stats.unknown_seqids[seqid] = stats.unknown_seqids.get(seqid, 0) + 1
                continue

            try:
                start = int(start_s)
                stop = int(stop_s)
            except ValueError:
                stats.malformed_lines += 1
                continue
            if start > stop:
                start, stop = stop, start

            # Only sub-transcript parts are hot enough to justify parsing their
            # attributes lazily; everything else needs the full dict anyway.
            if ftype in ("exon", "CDS"):
                attrs = parse_attributes(raw_attrs)
                parents = parse_multi_attribute(attrs.get("Parent", ""))
                if not parents:
                    # A standalone feature (RefSeq has one exon like this on the
                    # Arabidopsis mitochondrion), not a broken gene model: like
                    # any parentless row below, it is non-genic.
                    stats.non_genic_rows += 1
                    continue
                for parent_id in parents:
                    tx = transcripts.get(parent_id)
                    if tx is None:
                        gene = genes.get(parent_id)
                        if gene is not None:
                            # An exon/CDS parented straight to a gene (NCBI does
                            # this for a handful of models). Synthesize the
                            # transcript so the structure isn't lost.
                            tx = _Transcript(
                                f"{parent_id}-implicit", attrs, seqid,
                                gene.start, gene.stop, strand,
                                "transcript", implicit=True,
                            )
                            tx.transcript_accession = (
                                attrs.get("transcript_id") or gene.locus_tag or None
                            )
                            # Register under the *gene* id too: the remaining
                            # parts of this feature also point at the gene, and
                            # they must land on this same synthesized transcript
                            # rather than creating one implicit transcript per
                            # exon row.
                            transcripts[tx.gff_id] = tx
                            transcripts[parent_id] = tx
                            transcript_gene[tx.gff_id] = gene
                            gene.transcripts.append(tx)
                            stats.implicit_transcripts += 1
                        else:
                            pending_parts.setdefault(parent_id, []).append(
                                (ftype, start, stop, phase_s, _transl_table(attrs))
                            )
                            continue
                    if ftype == "exon":
                        tx.exons.append([start, stop])
                        stats.exons += 1
                    else:
                        tx.cds.append([start, stop])
                        stats.cds_rows += 1
                        if tx.protein_accession is None:
                            tx.protein_accession = attrs.get("protein_id")
                        if tx.transl_table is None:
                            tx.transl_table = _transl_table(attrs)
                        try:
                            tx.cds_phases.append(int(phase_s))
                        except ValueError:
                            tx.cds_phases.append(0)
                continue

            attrs = parse_attributes(raw_attrs)
            gff_id = attrs.get("ID")

            if ftype in GENE_TYPES:
                if not gff_id:
                    stats.malformed_lines += 1
                    continue
                genes[gff_id] = _Gene(gff_id, attrs, seqid, start, stop, strand, ftype)
                stats.genes += 1
                continue

            if ftype in TRANSCRIPT_PART_TYPES:
                # UTR/codon rows: derived from exons and CDS, so nothing to do.
                continue

            # Transcript-like: parented to a gene.
            parents = parse_multi_attribute(attrs.get("Parent", ""))
            if not parents:
                # A row with no Parent is a standalone annotation, not part of
                # any gene model — RefSeq functional elements are the bulk of
                # these. There is no gene to attach structure to, and the viewer
                # matches features by gene identity, so skip and count it.
                # Treating these as orphans buried the real anomalies: human
                # reported 275,876 "orphans" that were all functional elements.
                stats.non_genic_rows += 1
                continue
            parent_gene = next((genes[p] for p in parents if p in genes), None)
            if parent_gene is None:
                # Nested transcript: resolve through the parent transcript to
                # its gene, and keep it as a sibling transcript of that gene.
                parent_gene = next(
                    (transcript_gene[p] for p in parents if p in transcript_gene), None
                )
            if parent_gene is None:
                stats.orphan_transcripts += 1
                continue
            if not gff_id:
                stats.malformed_lines += 1
                continue

            tx = _Transcript(gff_id, attrs, seqid, start, stop, strand, ftype)
            transcripts[gff_id] = tx
            transcript_gene[gff_id] = parent_gene
            parent_gene.transcripts.append(tx)
            stats.transcripts += 1

            # Drain any parts that arrived before this transcript row.
            for part_type, p_start, p_stop, p_phase, p_table in pending_parts.pop(gff_id, []):
                if part_type == "exon":
                    tx.exons.append([p_start, p_stop])
                    stats.exons += 1
                else:
                    tx.cds.append([p_start, p_stop])
                    stats.cds_rows += 1
                    if tx.transl_table is None:
                        tx.transl_table = p_table
                    try:
                        tx.cds_phases.append(int(p_phase))
                    except ValueError:
                        tx.cds_phases.append(0)

        yield from ((rec, stats) for rec in flush())
