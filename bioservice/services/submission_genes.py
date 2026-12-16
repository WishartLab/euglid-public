"""Conservative gene-span projection through the existing assembly alignment.

Coordinates at the API boundary are 1-based inclusive. Internal CIGAR segments
are 0-based half-open; reverse alignments walk the query backwards. These are
candidate homologous loci, not inferred transcripts or proof of gene function.

When the reference gene carries its representative CDS, each CDS segment is
projected through the same alignment and the resulting upload sequence is
checked for an intact reading frame (``assess_cds``). That is the difference
between "this span looks like gene X" and "this copy of gene X still codes".
The reference's own CDS is read from the indexed reference FASTA first; a
reference model that does not itself translate cleanly under its genetic code
(a 5'/3'-partial CDS, a merged ribosomal-slippage model, the wrong code) is
reported as not assessed rather than blamed on the upload.
"""
from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import lru_cache
import json
import re
from pathlib import Path

from Bio.Data import CodonTable
import numpy as np
import pysam

from services.assembly_scan import iter_records

POLICY = {"min_coverage": 0.9, "min_identity": 0.8, "min_mapq": 20,
          "max_span_ratio": 1.5, "method": "minimap2-eqx-gene-span-v1",
          "cds_method": "projected-cds-local-indels-uncertainty-intact-protein-model-v4",
          "placement_scope": "reported qualifying primary alignments; secondary alignments suppressed"}
_CIGAR = re.compile(r"([1-9][0-9]*)([=XID])")
_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

CDS_STATUSES = ("intact", "frameshift", "premature_stop", "missing_start",
                "missing_stop", "partial", "sequence_uncertain", "not_assessed")
# A projected reference model with one of these calls gives way to the agreeing
# protein alignment's model when that one reads intact (_prefer_intact_protein_model).
REPLACEABLE_STATUSES = frozenset({"frameshift", "premature_stop", "missing_start", "missing_stop", "partial"})
STANDARD_CODE = 1

_GENE_FIELDS = ("gene_id", "name", "type", "product", "protein_accession", "uniprot_accession")


@lru_cache(maxsize=None)
def genetic_code(table_id: int):
    """``(forward, stops, starts)`` for an NCBI translation table id."""
    try:
        table = CodonTable.unambiguous_dna_by_id[table_id]
    except KeyError as exc:
        raise ValueError(f"Unknown NCBI genetic code {table_id}") from exc
    return dict(table.forward_table), frozenset(table.stop_codons), frozenset(table.start_codons)


def translate(cds: str, table_id: int = STANDARD_CODE) -> str:
    """Translate whole codons: ``*`` for a stop, ``X`` for a codon the table
    does not have (one holding any base but A, C, G or T). An ASCII CDS is
    translated through a codon table at array speed; anything else codon by
    codon, as ``_translate_codons``."""
    whole = len(cds) - len(cds) % 3
    try:
        bases = np.frombuffer(cds[:whole].encode("ascii"), dtype=np.uint8)
    except UnicodeEncodeError:
        return _translate_codons(cds, table_id)
    codes = _BASE_CODE[bases]
    return _codon_letters(table_id)[codes[0::3] * 25 + codes[1::3] * 5 + codes[2::3]].tobytes().decode("ascii")


def _translate_codons(cds: str, table_id: int = STANDARD_CODE) -> str:
    forward, stops, _starts = genetic_code(table_id)
    out = []
    for i in range(0, len(cds) - len(cds) % 3, 3):
        codon = cds[i:i + 3]
        out.append("*" if codon in stops else forward.get(codon, "X"))
    return "".join(out)


# Bases as codon digits: A, C, G, T are 0-3 and every other byte 4, which no
# codon table entry contains, so a codon with one reads X as it always has.
_BASE_CODE = np.full(256, 4, dtype=np.intp)
for _code, _base in enumerate(b"ACGT"):
    _BASE_CODE[_base] = _code


@lru_cache(maxsize=None)
def _codon_letters(table_id: int):
    """Each of the 125 codon digits' amino acid letter, as ``_translate_codons`` gives it."""
    forward, stops, _starts = genetic_code(table_id)
    letters = np.full(125, ord("X"), dtype=np.uint8)
    for first, a in enumerate("ACGT"):
        for second, b in enumerate("ACGT"):
            for third, c in enumerate("ACGT"):
                codon = a + b + c
                letters[first * 25 + second * 5 + third] = ord("*" if codon in stops else forward.get(codon, "X"))
    return letters


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def load_genes(path: Path, lengths: dict[str, int], circular=frozenset()) -> tuple[dict, int, int]:
    """Reference genes by contig, with the total and the unplaced count. A gene
    on a contig absent from the FASTA is unplaced, and so is one crossing the
    origin of a ``circular`` sequence (an organelle genome): NCBI gives such a
    gene coordinates past the sequence's end, which cannot be projected. A
    protein can still place either. Past the end of any other sequence, the
    export is invalid."""
    genes = defaultdict(list)
    total = unplaced = 0
    seen = set()
    with path.open() as file:
        for line in file:
            gene = json.loads(line)
            total += 1
            if gene["id"] in seen:
                raise ValueError("Duplicate reference gene ID in annotation artifact")
            seen.add(gene["id"])
            contig = gene["contig"]
            if contig not in lengths:
                unplaced += 1
                continue
            start, stop = gene["start"], gene["stop"]
            if (contig in circular and isinstance(start, int) and isinstance(stop, int)
                    and 1 <= start <= lengths[contig] < stop):
                unplaced += 1
                continue
            if not (isinstance(start, int) and isinstance(stop, int)
                    and 1 <= start <= stop <= lengths[contig] and gene["strand"] in (-1, 1)):
                raise ValueError("Invalid reference gene coordinates in annotation artifact")
            cds = gene.get("cds")
            if cds is not None:
                if not (isinstance(cds, list) and cds and all(
                        isinstance(seg, list) and len(seg) == 2
                        and isinstance(seg[0], int) and isinstance(seg[1], int)
                        and start <= seg[0] <= seg[1] <= stop for seg in cds)):
                    raise ValueError("Invalid reference CDS coordinates in annotation artifact")
                gene["cds"] = sorted(cds)
                table = gene.get("transl_table", STANDARD_CODE)
                if not isinstance(table, int) or table < 1:
                    raise ValueError("Invalid genetic code in annotation artifact")
                genetic_code(table)  # unknown ids fail here, before any alignment runs
            genes[contig].append(gene)
    if not total or not genes:
        raise ValueError("Reference annotations contain no genes on the local FASTA contigs")
    return genes, total, unplaced


def iter_segments(record):
    """Yield ``(t0, t1, q0, q1, op)`` per CIGAR operation, 0-based half-open.

    A generator, so a chromosome-length alignment is never held as a list; the
    endpoint check runs after the last operation, before the caller finishes.
    """
    if not record.cigar:
        raise ValueError("Missing base-level CIGAR for gene projection")
    t = record.target_start - 1
    q = record.query_start - 1 if record.strand == "+" else record.query_end
    direction = 1 if record.strand == "+" else -1
    end = 0
    for match in _CIGAR.finditer(record.cigar):
        if match.start() != end:
            raise ValueError("Gene projection requires an eqx CIGAR")
        end = match.end()
        length, op = int(match[1]), match[2]
        tn = t + (length if op != "I" else 0)
        qn = q + (direction * length if op != "D" else 0)
        yield t, tn, q, qn, op
        t, q = tn, qn
    expected_q = record.query_end if direction == 1 else record.query_start - 1
    if end != len(record.cigar) or t != record.target_end or q != expected_q:
        raise ValueError("CIGAR coordinates disagree with alignment endpoints")


# CIGAR operations by index, for the arrays ``cigar_arrays`` returns.
CIGAR_OPS = ("=", "X", "I", "D")
_OP_NAMES = np.array(CIGAR_OPS)
_OP_INDEX = np.full(256, -1, dtype=np.int8)
for _i, _op in enumerate(b"=XID"):
    _OP_INDEX[_op] = _i
_POW10 = 10 ** np.arange(19, dtype=np.int64)


def _parse_cigar(cigar):
    """``(lengths, ops)`` for a CIGAR in exactly ``iter_segments``' grammar
    (``[1-9][0-9]*[=XID]`` repeated, nothing else), or None for anything else."""
    try:
        text = np.frombuffer(cigar.encode("ascii"), dtype=np.uint8)
    except UnicodeEncodeError:
        return None
    code = _OP_INDEX[text]
    is_op = code >= 0
    digit = text.astype(np.int64) - 48
    is_digit = (digit >= 0) & (digit <= 9)
    if not text.size or not is_op[-1] or not np.all(is_op | is_digit):
        return None
    op_at = np.flatnonzero(is_op)
    run_start = np.empty_like(op_at)
    run_start[0], run_start[1:] = 0, op_at[:-1] + 1
    width = op_at - run_start
    if (width == 0).any() or (text[run_start] == 48).any() or width.max() >= len(_POW10):
        return None
    # Each digit's place value within its number; the operation letter adds 0.
    place = np.repeat(op_at, width + 1) - np.arange(text.size) - 1
    value = np.where(is_digit, digit * _POW10[np.maximum(place, 0)], 0)
    return np.add.reduceat(value, run_start), code[op_at].astype(np.int64)


def cigar_arrays(record):
    """``iter_segments`` as arrays: ``(t0, t1, q0, q1, ops)``, one element per
    CIGAR operation, ``ops`` indexing ``CIGAR_OPS``. The same values, checks and
    errors, at array speed: walking a primate-to-human alignment's 83 million
    operations one at a time took about 250 s of the comparison. A CIGAR outside
    the grammar goes through ``iter_segments`` itself, so it fails with exactly
    the message it always has."""
    if not record.cigar:
        raise ValueError("Missing base-level CIGAR for gene projection")
    parsed = _parse_cigar(record.cigar)
    if parsed is None:
        # Raises iter_segments' own error for every malformed CIGAR; only a
        # number too long for int64 gets past it, to fail the endpoint check.
        columns = list(zip(*iter_segments(record))) or [()] * 5
        return (*(np.array(column, dtype=np.int64) for column in columns[:4]),
                np.array([CIGAR_OPS.index(op) for op in columns[4]], dtype=np.int64))
    lengths, ops = parsed
    t_step = np.where(ops == 2, 0, lengths)
    q_step = np.where(ops == 3, 0, lengths)
    t1 = (record.target_start - 1) + np.cumsum(t_step)
    t0 = t1 - t_step
    if record.strand == "+":
        q1 = (record.query_start - 1) + np.cumsum(q_step)
        q0 = q1 - q_step
        expected_q = record.query_end
    else:
        q1 = record.query_end - np.cumsum(q_step)
        q0 = q1 + q_step
        expected_q = record.query_start - 1
    if int(t1[-1]) != record.target_end or int(q1[-1]) != expected_q:
        raise ValueError("CIGAR coordinates disagree with alignment endpoints")
    return t0, t1, q0, q1, ops


class _Walk:
    """One alignment's CIGAR operations as arrays (``cigar_arrays``), for
    projecting many reference spans through it."""

    __slots__ = ("t0", "t1", "q0", "q1", "ops", "direction")

    def __init__(self, record):
        self.t0, self.t1, self.q0, self.q1, self.ops = cigar_arrays(record)
        self.direction = 1 if record.strand == "+" else -1

    def between(self, lo, hi):
        """The operations a walk from reference position ``lo`` visits before
        one starts at or after ``hi``: from the first ending after ``lo``. Both
        ends are nondecreasing along the alignment, so two binary searches find
        them."""
        first = int(np.searchsorted(self.t1, lo, side="right"))
        return slice(first, max(first, int(np.searchsorted(self.t0, hi, side="left"))))


def _project_span(lo, hi, walk):
    """Project the 0-based half-open reference span ``[lo, hi)``.

    Returns ``(coverage, identity, start, stop)`` with 1-based inclusive upload
    coordinates, or None when no reference base of the span is aligned. An
    insertion inside the span adds its upload bases to the columns; every other
    operation adds the part of it inside the span, and = and X operations also
    place it on the upload.
    """
    span = walk.between(lo, hi)
    t0, t1, q0, q1, ops = walk.t0[span], walk.t1[span], walk.q0[span], walk.q1[span], walk.ops[span]
    inserted = ops == 2
    columns = int(np.abs(q1 - q0)[inserted & (lo < t0) & (t0 < hi)].sum())
    left, right = np.maximum(lo, t0), np.minimum(hi, t1)
    length = right - left
    inside = ~inserted & (length > 0)
    columns += int(length[inside].sum())
    aligned = inside & (ops <= 1)
    if not aligned.any():
        return None
    covered = int(length[aligned].sum())
    matches = int(length[aligned & (ops == 0)].sum())
    start, first, last = q0[aligned], left[aligned] - t0[aligned], right[aligned] - t0[aligned]
    ends = np.concatenate((start + walk.direction * first, start + walk.direction * last))
    coverage = covered / (hi - lo)
    identity = matches / columns if columns else 0
    return coverage, identity, int(ends.min()) + 1, int(ends.max())


def _project(gene, record, walk):
    lo, hi = gene["start"] - 1, gene["stop"]
    span = _project_span(lo, hi, walk)
    if span is None:
        return None
    coverage, identity, start, stop = span
    if coverage < POLICY["min_coverage"] or identity < POLICY["min_identity"]:
        return None
    if (stop - start + 1) / (hi - lo) > POLICY["max_span_ratio"]:
        return None
    projected = {
        "reference_id": gene["id"],
        **{field: gene.get(field) for field in _GENE_FIELDS},
        "contig": record.query_name, "start": start, "stop": stop,
        "strand": gene["strand"] * (1 if record.strand == "+" else -1),
        "reference_contig": gene["contig"], "reference_start": gene["start"],
        "reference_stop": gene["stop"], "reference_strand": gene["strand"],
        "coverage": round(coverage, 4), "identity": round(identity, 4), "mapq": record.mapq,
        "transl_table": gene.get("transl_table", STANDARD_CODE),
    }
    if gene.get("cds"):
        # Each CDS segment is projected on its own so an exon lost from the
        # alignment is counted rather than silently bridged.
        placed, missing, clipped, local_indels = [], 0, False, []
        for seg_start, seg_stop in gene["cds"]:
            clipped |= seg_start < record.target_start or seg_stop > record.target_end
            # Keep each local frame disruption, even when later indels restore
            # the final CDS length modulo three. Intronic indels are excluded.
            span = walk.between(seg_start - 1, seg_stop)
            t0, t1, q0, q1, ops = walk.t0[span], walk.t1[span], walk.q0[span], walk.q1[span], walk.ops[span]
            size = np.where((ops == 2) & (seg_start - 1 < t0) & (t0 < seg_stop), np.abs(q1 - q0),
                            np.where(ops == 3, np.maximum(0, np.minimum(t1, seg_stop) - np.maximum(t0, seg_start - 1)), 0))
            for index in np.flatnonzero(size).tolist():
                indel = int(size[index])
                local_indels.append({"operation": CIGAR_OPS[ops[index]], "length": indel,
                    "reference_start_0": max(int(t0[index]), seg_start - 1), "frame_disrupting": indel % 3 != 0})
            seg = _project_span(seg_start - 1, seg_stop, walk)
            if seg is None:
                missing += 1
            else:
                placed.append([seg[2], seg[3]])
        projected["cds"] = {
            "source": "reference_model", "segments": sorted(placed), "missing_segments": missing,
            "reference_segments": gene["cds"], "incomplete": clipped, "local_indels": local_indels,
            "reference_length": sum(stop - start + 1 for start, stop in gene["cds"]),
        }
    return projected


def _placement(hit):
    return {key: hit[key] for key in ("contig", "start", "stop", "strand", "coverage", "identity", "mapq")}


def protein_cds(placement: dict) -> dict:
    """A CDS model taken from the miniprot alignment itself, for genes whose
    reference carries no usable coding model. An alignment that does not reach
    both ends of the protein cannot vouch for start or stop codons."""
    return {
        "source": "protein_alignment", "segments": placement["cds"], "missing_segments": 0,
        "reference_length": None, "incomplete": placement["coverage"] < 1,
    }


def project_genes(genes, records, *, check_deadline=lambda: None):
    """Return ``(supported, ambiguous)``.

    ``ambiguous`` lists genes with more than one distinct qualifying placement,
    each with every placement, so duplicated loci are reported rather than
    asserted at one place or silently dropped.
    """
    indexes = {}
    for contig, items in genes.items():
        items.sort(key=lambda g: g["start"])
        max_stop = 0
        stops = []
        for gene in items:
            max_stop = max(max_stop, gene["stop"])
            stops.append(max_stop)
        indexes[contig] = ([g["start"] for g in items], stops)
    placements = defaultdict(dict)
    for record in records:
        check_deadline()
        if (record.target_name not in genes or record.alignment_type != "P"
                or not POLICY["min_mapq"] <= record.mapq < 255):
            continue
        walk = _Walk(record)
        starts, stops = indexes[record.target_name]
        first = bisect_left(stops, record.target_start)
        last = bisect_right(starts, record.target_end)
        for gene in genes[record.target_name][first:last]:
            check_deadline()
            projected = _project(gene, record, walk)
            if projected:
                key = (projected["contig"], projected["start"], projected["stop"], projected["strand"])
                placements[gene["id"]][key] = projected
    # Do not turn duplicated/ambiguous placements into asserted orthologues.
    supported, ambiguous = [], []
    for hits in placements.values():
        if len(hits) == 1:
            supported.append(next(iter(hits.values())))
            continue
        first = next(iter(hits.values()))
        ambiguous.append({
            "reference_id": first["reference_id"],
            **{field: first[field] for field in _GENE_FIELDS},
            "reference_contig": first["reference_contig"], "reference_start": first["reference_start"],
            "reference_stop": first["reference_stop"],
            "placements": sorted(({"evidence": "nucleotide", **_placement(h)} for h in hits.values()),
                                 key=lambda p: (p["contig"], p["start"])),
        })
    supported.sort(key=lambda g: (g["contig"], g["start"], g["reference_id"]))
    ambiguous.sort(key=lambda g: g["reference_id"])
    return supported, ambiguous


def _reference_cds_check(gene, fasta):
    """Read the reference's own CDS and confirm it is a clean open reading frame.

    Returns ``(ok, first_codon, reason)``. Only a clean reference model can be
    compared against; anything else is the reference's problem, not the upload's.
    """
    cds = gene["cds"]
    table = gene["transl_table"]
    sequence = "".join(
        fasta.fetch(gene["reference_contig"], start - 1, stop) for start, stop in cds["reference_segments"]
    ).upper()
    if gene["reference_strand"] == -1:
        sequence = reverse_complement(sequence)
    if set(sequence) - set("ACGT"):
        return False, None, "reference CDS contains ambiguous coding bases"
    if len(sequence) % 3:
        return False, None, "reference CDS length is not a codon multiple"
    protein = translate(sequence, table)
    if "*" in protein[:-1]:
        return False, None, "reference CDS has an internal stop under its genetic code"
    if not protein.endswith("*"):
        return False, None, "reference CDS lacks a terminal stop codon"
    if sequence[:3] not in genetic_code(table)[2]:
        return False, None, "reference CDS does not begin with a start codon"
    return True, sequence[:3], None


def _coding_sequence(gene, contig_sequence):
    sequence = "".join(contig_sequence[start - 1:stop] for start, stop in gene["cds"]["segments"])
    return reverse_complement(sequence) if gene["strand"] == -1 else sequence


def _assess(gene, contig_sequence):
    cds = gene["cds"]
    table = gene.get("transl_table", STANDARD_CODE)
    sequence = _coding_sequence(gene, contig_sequence)
    protein = translate(sequence, table)
    reference_start = cds.get("reference_start_codon")
    protein_evidence = gene.get("protein") or {}
    use_protein = cds["source"] == "protein_alignment" or protein_evidence.get("agrees_with_nucleotide")
    ambiguous_bases = len(sequence) - sum(sequence.count(base) for base in "ACGT")
    local_frameshifts = sum(event["frame_disrupting"] for event in cds.get("local_indels", []))
    protein_frameshifts = protein_evidence.get("frameshifts", 0) if use_protein else 0
    protein_stops = protein_evidence.get("stop_codons", 0) if use_protein else 0
    cds["assessment"] = {"coding_complete": not (cds["missing_segments"] or cds.get("incomplete", False)),
        "ambiguous_bases": ambiguous_bases, "sequence_uncertain": ambiguous_bases > 0,
        "length_modulo_three": len(sequence) % 3, "local_frameshift_events": local_frameshifts,
        "protein_frameshift_events": protein_frameshifts, "protein_internal_stops": protein_stops,
        "internal_stop_codons": protein[:-1].count("*"),
        "track_disagreement": protein_evidence.get("agrees_with_nucleotide") is False}
    if cds["missing_segments"] or cds.get("incomplete"):
        status = "partial"
    elif len(sequence) % 3 or local_frameshifts or protein_frameshifts:
        status = "frameshift"
    elif "*" in protein[:-1] or protein_stops:
        status = "premature_stop"
    elif ambiguous_bases:
        status = "sequence_uncertain"
    elif sequence[:3] != reference_start and (
            reference_start is not None or sequence[:3] not in genetic_code(table)[2]):
        # A changed initiation codon counts even if the new one is a formally
        # permitted alternative start; the reference is what we compare to.
        status = "missing_start"
    elif not protein.endswith("*"):
        status = "missing_stop"
    else:
        status = "intact"
    cds.update({
        "status": status, "length": len(sequence),
        # Residues before the first stop: the protein this copy could still make.
        "protein_length": len(protein.split("*")[0]),
    })


def _prefer_intact_protein_model(gene, contig_sequence):
    """Take the agreeing protein alignment's coding model when the projected
    reference model reads as disrupted and the protein's reads intact.

    The whole-genome alignment does not know where splice sites are, and at
    some divergence it moves an exon end by a few bases. miniprot aligns the
    reference protein across splice sites. On D. simulans against
    D. melanogaster (87% identity, 22 October 2026), 386 genes read as
    frameshifted through the projection while an agreeing miniprot model was
    clean over the whole protein. The projected model and its call are kept
    under ``projected_model``.
    """
    cds, protein = gene["cds"], gene.get("protein") or {}
    if (cds["source"] != "reference_model" or cds["status"] not in REPLACEABLE_STATUSES
            or not protein.get("agrees_with_nucleotide") or not protein.get("cds")):
        return
    candidate = {**gene, "cds": {**protein_cds(protein), "reference_length": cds.get("reference_length"),
                                 "reference_start_codon": cds.get("reference_start_codon")}}
    _assess(candidate, contig_sequence)
    if candidate["cds"]["status"] != "intact":
        return
    gene["cds"] = {**candidate["cds"], "projected_model": {key: cds[key] for key in (
        "status", "segments", "missing_segments", "incomplete", "local_indels", "assessment", "length",
        "protein_length") if key in cds}}


def assess_cds(genes, upload_fasta_path, *, reference_fasta_path=None,
               check_deadline=lambda: None, also_read=None, proteins=None) -> dict[str, int]:
    """Read each candidate's projected CDS off the upload and classify its frame.

    Streams the upload once, holding one contig in memory at a time and only
    for contigs that carry candidates with a CDS. Reference-model CDS are first
    validated against the indexed reference FASTA (``reference_fasta_path``);
    when it is not supplied those genes are not assessed. Returns a status
    histogram.

    ``also_read`` maps further contig names to callbacks that receive the
    contig's uppercase sequence in the same pass, so the assembly report gets
    its sequence-dependent figures without a second read of the upload.
    ``proteins``, when given, receives the protein of every gene that reads
    intact, by reference gene id, for transferred_proteins.faa.
    """
    also_read = also_read or {}
    wanted = defaultdict(list)
    reference = None
    try:
        for gene in genes:
            cds = gene.get("cds")
            if cds is None or "segments" not in cds:
                gene["cds"] = {**(cds or {}), "status": "not_assessed"}
                continue
            if cds["source"] == "reference_model":
                if reference is None and reference_fasta_path:
                    reference = pysam.FastaFile(str(reference_fasta_path))
                if reference is None:
                    cds.update({"status": "not_assessed", "reason": "reference sequence unavailable"})
                    continue
                ok, first_codon, reason = _reference_cds_check(gene, reference)
                if ok:
                    cds["reference_start_codon"] = first_codon
                else:
                    protein = gene.get("protein")
                    if protein and protein.get("agrees_with_nucleotide") and protein.get("cds"):
                        # The reference model is unusable but the protein
                        # alignment supplies its own coding model.
                        gene["cds"] = {**protein_cds(protein), "reference_model_note": reason}
                    else:
                        cds.update({"status": "not_assessed", "reason": reason})
                        continue
            wanted[gene["contig"]].append(gene)
    finally:
        if reference is not None:
            reference.close()
    if wanted or also_read:
        # One contig in memory at a time, read in bulk (iter_records).
        for current, sequence in iter_records(upload_fasta_path, lambda name: name in wanted or name in also_read,
                                              check_deadline=check_deadline):
            contig_sequence = sequence.upper()
            for gene in wanted.get(current, ()):
                _assess(gene, contig_sequence)
                _prefer_intact_protein_model(gene, contig_sequence)
                if proteins is not None and gene["cds"]["status"] == "intact":
                    protein = translate(_coding_sequence(gene, contig_sequence),
                                        gene.get("transl_table", STANDARD_CODE))
                    proteins[gene["reference_id"]] = protein.rstrip("*")
            if current in also_read:
                also_read[current](contig_sequence)
    for gene in genes:
        if "status" not in gene["cds"]:
            raise ValueError("Upload FASTA no longer contains a contig with candidate genes")
    return cds_status_counts(genes)


def cds_status_counts(genes) -> dict[str, int]:
    histogram = {status: 0 for status in CDS_STATUSES}
    for gene in genes:
        histogram[gene["cds"]["status"]] += 1
    return histogram
