"""Helixer's predictions reconciled with the genes transferred from the reference.

Precedence follows the evidence: the nucleotide projection, then the protein
placement (both already in genes.json, one gene per locus), then Helixer. The
rule is the one measured on the transfer ladders on 17 November 2026
(docs/FASTA_PIPELINE.md, "Helixer added to the transfer"):

- Only Helixer genes with a coding model count; Helixer predicts protein-coding
  genes, and the measurement scored those.
- A Helixer gene is added when its span touches no transferred gene on the
  same strand (spans 1-based inclusive; touching means sharing a base). A
  gene on the opposite strand is kept: antisense and nested genes are real.
- A prediction set aside is recorded on every transferred gene it touches on
  that strand: ``agrees`` when the two coding models share at least half of
  the shorter (the one-gene-per-locus test; a transferred gene without a
  coding model is compared by its span), ``differs`` otherwise.

Transferred genes are genes.json's ``genes``. Genes with several candidate
loci (``ambiguous``) are not transferred: a prediction is added at such a
locus all the same, and it records the gene whose candidate locus it overlaps.

An added gene keeps Helixer's own gene and transcript IDs and takes nothing of
any reference gene: no name, product or identifier. Its coding sequence is read
off the upload and checked on its own (start, stop, internal stops, a whole
number of codons), under the genetic code the transferred genes on the same
upload sequence record (GENETIC_CODE_POLICY).

The comparison's own artifacts are not changed. This writes:

    helixer.json         added genes, evidence on transferred genes, counts,
                         provenance (submission-helixer-v1)
    helixer.cgview.json  the submission map's Helixer layer
    gene_models.gff3     transferred genes (source EUGLID) and added genes
                         (source Helixer), one GFF3
"""
from __future__ import annotations

from collections import Counter, defaultdict
import json
from datetime import datetime, timezone
from pathlib import Path

from services.ComparativeJson import atomic_write_json
from services.GFF3GeneStructures import ParseStats, iter_gene_structures, parse_attributes
from services.assembly_report import _escape, _phases
from services.assembly_scan import iter_records
from services.run_receipt import sha256_file
from services.submission_genes import STANDARD_CODE, genetic_code, reverse_complement, translate

FORMAT = "submission-helixer-v1"
DATA_FILE = "helixer.json"
MAP_LAYER_FILE = "helixer.cgview.json"
GENE_MODELS_FILE = "gene_models.gff3"
POLICY = {
    "method": "helixer-same-strand-span-v1",
    "precedence": ["nucleotide", "protein", "helixer"],
    "added_when": "its gene span shares no base with a transferred gene on the same strand",
    "coding_only": True,
    "agreement": "one-gene-per-locus-v1",
    "min_cds_overlap_of_shorter": 0.5,
    "measured": "FASTA_PIPELINE.md, Helixer added to the transfer (17 November 2026)",
}
GENETIC_CODE_POLICY = ("the NCBI genetic code most transferred genes on the same upload sequence record; "
                       "else the code most transferred genes on the upload record; else the standard code (1)")
_BIN = 100_000
# EUGLID's own IDs in the transferred GFF3, which a Helixer ID must not repeat.
_TRANSFERRED_ID_PREFIX = "candidate_"


class MalformedOutput(ValueError):
    """Helixer's GFF3 cannot be read as gene models on this upload."""


# ---------------------------------------------------------------------------
# Reading Helixer's GFF3
# ---------------------------------------------------------------------------

def _validate_rows(path: Path, lengths: dict[str, int]) -> None:
    """Every feature row on an upload sequence, inside it, with a strand, and
    every gene ID once."""
    genes = set()
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                raise MalformedOutput(f"line {number} has {len(fields)} columns, not 9")
            seqid, kind, start, stop, strand = fields[0], fields[2], fields[3], fields[4], fields[6]
            if seqid not in lengths:
                raise MalformedOutput(f"line {number} is on {seqid!r}, which is not an uploaded sequence")
            if not (start.isdigit() and stop.isdigit()) or not 1 <= int(start) <= int(stop) <= lengths[seqid]:
                raise MalformedOutput(f"line {number} has coordinates {start}-{stop} outside {seqid} "
                                      f"(1-{lengths[seqid]})")
            if strand not in ("+", "-"):
                raise MalformedOutput(f"line {number} has no strand ({strand!r})")
            if kind == "gene":
                gene_id = parse_attributes(fields[8]).get("ID")
                if not gene_id:
                    raise MalformedOutput(f"line {number} is a gene without an ID")
                if gene_id in genes:
                    raise MalformedOutput(f"gene ID {gene_id} appears twice")
                if gene_id.startswith(_TRANSFERRED_ID_PREFIX):
                    raise MalformedOutput(f"gene ID {gene_id} could be mistaken for a transferred gene's")
                genes.add(gene_id)


def read_predictions(path: Path, lengths: dict[str, int]) -> tuple[list[dict], dict]:
    """Helixer's genes on the upload, each with its representative transcript
    (the longest coding model, as the reference GFF3 reader chooses it), and a
    count of what was read. MalformedOutput when the GFF3 cannot be trusted."""
    _validate_rows(path, lengths)
    loci, chosen, transcripts = {}, {}, Counter()
    stats = ParseStats()

    def locus(record):
        loci[record["gene_gff_id"]] = record

    for record, _ in iter_gene_structures(str(path), valid_seqids=lengths, stats=stats, gene_cb=locus):
        transcripts[record["gene_gff_id"]] += 1
        if record["is_representative"]:
            chosen[record["gene_gff_id"]] = record
    if stats.malformed_lines or stats.orphan_parts or stats.orphan_transcripts:
        raise MalformedOutput(f"{stats.malformed_lines} malformed lines, {stats.orphan_parts} exon or CDS rows and "
                              f"{stats.orphan_transcripts} transcripts without a parent")
    genes, non_coding = [], 0
    for gene_id, record in loci.items():
        transcript = chosen.get(gene_id)
        if not transcript or not transcript["cds"]:
            non_coding += 1
            continue
        strand = -1 if record["orientation"] == "minus" else 1
        cds = [list(segment) for segment in transcript["cds"]]
        if cds[0][0] < record["start"] or cds[-1][1] > record["stop"]:
            raise MalformedOutput(f"gene {gene_id} has coding sequence outside its span")
        genes.append({"id": gene_id, "transcript_id": transcript["transcript_gff_id"],
                      "contig": record["chromosome_accession"], "start": record["start"], "stop": record["stop"],
                      "strand": strand, "exons": [list(e) for e in transcript["exons"]], "cds": cds,
                      "utr5": [list(u) for u in transcript["utr5"]], "utr3": [list(u) for u in transcript["utr3"]],
                      "transcripts": transcripts[gene_id]})
    order = {name: index for index, name in enumerate(lengths)}
    genes.sort(key=lambda g: (order[g["contig"]], g["start"], g["stop"], g["id"]))
    return genes, {"genes": len(loci), "coding_genes": len(genes), "non_coding_genes": non_coding,
                   "transcripts": stats.transcripts}


# ---------------------------------------------------------------------------
# Reconciliation
# ---------------------------------------------------------------------------

def _length(segments) -> int:
    return sum(stop - start + 1 for start, stop in segments)


def _overlap(xs, ys) -> int:
    """Bases two sorted, non-overlapping interval lists share (1-based inclusive)."""
    i = j = total = 0
    while i < len(xs) and j < len(ys):
        lo, hi = max(xs[i][0], ys[j][0]), min(xs[i][1], ys[j][1])
        if lo <= hi:
            total += hi - lo + 1
        if xs[i][1] < ys[j][1]:
            i += 1
        else:
            j += 1
    return total


def _coding(gene) -> list[list[int]]:
    """A gene's coding segments, sorted; its span when it has none."""
    cds = gene.get("cds")
    segments = cds.get("segments") if isinstance(cds, dict) else cds
    segments = sorted([min(a, b), max(a, b)] for a, b in (segments or []))
    return segments or [[gene["start"], gene["stop"]]]


def agreement(prediction, transferred) -> dict:
    """``agrees`` when the coding models share at least half of the shorter."""
    mine, theirs = _coding(prediction), _coding(transferred)
    shared = _overlap(mine, theirs)
    shorter = min(_length(mine), _length(theirs))
    fraction = shared / shorter if shorter else 0.0
    return {"status": "agrees" if fraction >= POLICY["min_cds_overlap_of_shorter"] else "differs",
            "shared_coding_bases": shared, "fraction_of_shorter": round(fraction, 4),
            "compared": "coding models" if (transferred.get("cds") or {}).get("segments") else
                        "coding model against the transferred gene's span"}


class _Index:
    """Genes by (sequence, 100 kb bin), for span-overlap lookups."""

    def __init__(self, genes):
        self.genes = genes
        self.bins = defaultdict(list)
        for k, gene in enumerate(genes):
            for b in range(gene["start"] // _BIN, gene["stop"] // _BIN + 1):
                self.bins[gene["contig"], b].append(k)

    def touching(self, gene):
        seen = set()
        for b in range(gene["start"] // _BIN, gene["stop"] // _BIN + 1):
            for k in self.bins.get((gene["contig"], b), ()):
                if k in seen:
                    continue
                seen.add(k)
                other = self.genes[k]
                if other["start"] <= gene["stop"] and gene["start"] <= other["stop"]:
                    yield other


def _named(gene) -> dict:
    return {"reference_id": gene["reference_id"], "name": gene.get("name")}


def reconcile(transferred: list[dict], several_loci: list[dict], predictions: list[dict]):
    """``(added, evidence, counts)``: the predictions added as genes, the
    Helixer evidence on each transferred gene a prediction set aside touches,
    and how many of each."""
    index = _Index(transferred)
    placements = [{**locus, "reference_id": entry["reference_id"], "name": entry.get("name")}
                  for entry in several_loci for locus in entry.get("placements") or []]
    loci = _Index(placements)
    added, evidence = [], defaultdict(list)
    set_aside = Counter()
    for prediction in predictions:
        touching = list(index.touching(prediction))
        same = [gene for gene in touching if gene["strand"] == prediction["strand"]]
        if same:
            verdicts = []
            for gene in same:
                verdict = agreement(prediction, gene)
                verdicts.append(verdict["status"])
                evidence[gene["reference_id"]].append({
                    "helixer_id": prediction["id"], "contig": prediction["contig"], "start": prediction["start"],
                    "stop": prediction["stop"], "strand": prediction["strand"], **verdict})
            set_aside["agrees" if "agrees" in verdicts else "differs"] += 1
            continue
        gene = {**prediction, "evidence": ["helixer"]}
        opposite = [_named(other) for other in touching]
        if opposite:
            gene["opposite_strand_of"] = opposite
        candidate_loci = {other["reference_id"]: _named(other) for other in loci.touching(prediction)
                          if other["strand"] == prediction["strand"]}
        if candidate_loci:
            gene["candidate_locus_of"] = list(candidate_loci.values())
        added.append(gene)
    records = []
    for reference_id in sorted(evidence):
        predictions_here = sorted(evidence[reference_id], key=lambda p: (p["start"], p["helixer_id"]))
        status = "agrees" if any(p["status"] == "agrees" for p in predictions_here) else "differs"
        records.append({"reference_id": reference_id, "status": status, "predictions": predictions_here})
    counts = {"added": len(added), "set_aside": set_aside["agrees"] + set_aside["differs"],
              "set_aside_agrees": set_aside["agrees"], "set_aside_differs": set_aside["differs"],
              "transferred_genes_agreeing": sum(1 for r in records if r["status"] == "agrees"),
              "transferred_genes_differing": sum(1 for r in records if r["status"] == "differs"),
              "added_opposite_strand_of_transferred": sum(1 for g in added if g.get("opposite_strand_of")),
              "added_at_a_candidate_locus": sum(1 for g in added if g.get("candidate_locus_of"))}
    return added, records, counts


# ---------------------------------------------------------------------------
# Reading frames of added genes
# ---------------------------------------------------------------------------

def genetic_codes(transferred: list[dict]) -> tuple[dict[str, int], int]:
    """The code each upload sequence's transferred genes mostly record, and the
    upload's (GENETIC_CODE_POLICY). Ties go to the lower table number."""
    by_contig, overall = defaultdict(Counter), Counter()
    for gene in transferred:
        table = gene.get("transl_table")
        if table is None:
            continue
        by_contig[gene["contig"]][int(table)] += 1
        overall[int(table)] += 1
    pick = lambda counts: min(counts.items(), key=lambda item: (-item[1], item[0]))[0]
    default = pick(overall) if overall else STANDARD_CODE
    return {contig: pick(counts) for contig, counts in by_contig.items()}, default


def assess(gene: dict, contig_sequence: str, table: int) -> dict:
    """A Helixer coding model read off the upload, with no reference to compare:
    a whole number of codons, no internal stop, unambiguous bases, a start
    codon of its genetic code, a terminal stop."""
    sequence = "".join(contig_sequence[start - 1:stop] for start, stop in gene["cds"])
    if gene["strand"] == -1:
        sequence = reverse_complement(sequence)
    protein = translate(sequence, table)
    ambiguous = len(sequence) - sum(sequence.count(base) for base in "ACGT")
    internal = protein[:-1].count("*")
    if len(sequence) % 3:
        status = "frameshift"
    elif internal:
        status = "premature_stop"
    elif ambiguous:
        status = "sequence_uncertain"
    elif sequence[:3] not in genetic_code(table)[2]:
        status = "missing_start"
    elif not protein.endswith("*"):
        status = "missing_stop"
    else:
        status = "intact"
    return {"segments": gene["cds"], "status": status, "length": len(sequence),
            "protein_length": len(protein.split("*")[0]), "translation_table": table,
            "start_codon": sequence[:3], "assessment": {"length_modulo_three": len(sequence) % 3,
                                                        "internal_stop_codons": internal, "ambiguous_bases": ambiguous}}


def assess_all(added: list[dict], upload_fasta: Path, lengths: dict[str, int], codes: dict[str, int],
               default_code: int) -> Counter:
    wanted = defaultdict(list)
    for gene in added:
        wanted[gene["contig"]].append(gene)
    seen = set()
    for name, sequence in iter_records(upload_fasta, lambda name: name in wanted):
        if len(sequence) != lengths[name]:
            raise ValueError(f"Upload sequence {name} is {len(sequence)} bp, not the {lengths[name]} bp compared")
        upper = sequence.upper()
        for gene in wanted[name]:
            gene["cds"] = assess(gene, upper, codes.get(name, default_code))
        seen.add(name)
    missing = set(wanted) - seen
    if missing:
        raise ValueError(f"Upload FASTA no longer holds {len(missing)} sequences with predictions "
                         f"({', '.join(sorted(missing)[:3])})")
    return Counter(gene["cds"]["status"] for gene in added)


# ---------------------------------------------------------------------------
# Gene-model GFF3
# ---------------------------------------------------------------------------

def _gff_row(contig, source, kind, start, stop, strand, attrs, phase="."):
    value_of = lambda value: ",".join(map(_escape, value)) if isinstance(value, list) else _escape(value)
    return "\t".join([_escape(contig), source, kind, str(start), str(stop), ".", "+" if strand == 1 else "-",
                      str(phase), ";".join(f"{key}={value_of(value)}" for key, value in attrs.items()
                                           if value is not None)]) + "\n"


def write_gene_models(path: Path, transferred_gff: Path | None, contigs: list[tuple[str, int]], added: list[dict]):
    """The transferred genes exactly as transferred_genes.gff3 writes them, then
    the added Helixer genes, with Helixer in the source column."""
    tmp = Path(path).with_suffix(".tmp")
    with tmp.open("w") as stream:
        stream.write("##gff-version 3\n# Coordinates: 1-based inclusive. Source EUGLID: genes transferred from the "
                     "reference by homology (see transferred_genes.gff3). Source Helixer: genes Helixer predicted de "
                     "novo where no transferred gene lies on the same strand; they carry Helixer's IDs and no "
                     "reference gene's name, product or identifiers. valid_ORF=false marks a coding model that does "
                     "not read intact on the upload (see reading_frame).\n")
        for name, length in contigs:
            stream.write(f"##sequence-region {_escape(name)} 1 {length}\n")
        if transferred_gff is not None and Path(transferred_gff).is_file():
            with Path(transferred_gff).open() as source:
                for line in source:
                    if line.strip() and not line.startswith("#"):
                        stream.write(line if line.endswith("\n") else line + "\n")
        for gene in added:
            cds = gene["cds"]
            strand, contig, rna = gene["strand"], gene["contig"], gene["transcript_id"]
            stream.write(_gff_row(contig, "Helixer", "gene", gene["start"], gene["stop"], strand, {
                "ID": gene["id"], "evidence": "helixer", "gene_biotype": "protein_coding",
                "reading_frame": cds["status"], "valid_ORF": "true" if cds["status"] == "intact" else "false",
                "transl_table": cds["translation_table"],
                "Note": "Helixer de novo prediction; no reference gene"}))
            stream.write(_gff_row(contig, "Helixer", "mRNA", gene["start"], gene["stop"], strand,
                                  {"ID": rna, "Parent": gene["id"]}))
            for number, (start, stop) in enumerate(gene["exons"], 1):
                stream.write(_gff_row(contig, "Helixer", "exon", start, stop, strand,
                                      {"ID": f"{rna}.exon.{number}", "Parent": rna}))
            utrs = [("five_prime_UTR", u) for u in gene.get("utr5") or []] + \
                   [("three_prime_UTR", u) for u in gene.get("utr3") or []]
            for kind, (start, stop) in sorted(utrs, key=lambda item: item[1][0]):
                stream.write(_gff_row(contig, "Helixer", kind, start, stop, strand, {"Parent": rna}))
            for (start, stop), phase in zip(cds["segments"], _phases(cds["segments"], strand)):
                stream.write(_gff_row(contig, "Helixer", "CDS", start, stop, strand,
                                      {"ID": f"{rna}.CDS", "Parent": rna}, phase))
    tmp.replace(path)


# ---------------------------------------------------------------------------
# The whole step
# ---------------------------------------------------------------------------

def merge(directory: Path, *, job_id: str, upload_fasta: Path, raw_gff3: Path, run: dict | None,
          map_layer) -> dict:
    """Reconcile, check reading frames and write the three files; the summary.

    ``map_layer(added, contigs, evidence)`` builds the submission map's layer
    (services/submission_map.helixer_layer)."""
    directory = Path(directory)
    genes_path = directory / "genes.json"
    if not genes_path.is_file():
        raise FileNotFoundError("genes.json is missing: the comparison has no transferred genes to reconcile with")
    if not Path(raw_gff3).is_file():
        raise FileNotFoundError("Helixer's GFF3 is missing")
    payload = json.loads(genes_path.read_text())
    contigs = [(c["name"], int(c["length"])) for c in payload.get("contigs") or []]
    if not contigs:
        raise ValueError("genes.json does not list the upload's sequences")
    lengths = dict(contigs)
    transferred = payload.get("genes") or []
    predictions, read = read_predictions(Path(raw_gff3), lengths)
    added, evidence, counts = reconcile(transferred, payload.get("ambiguous") or [], predictions)
    codes, default_code = genetic_codes(transferred)
    cds_status = assess_all(added, Path(upload_fasta), lengths, codes, default_code)
    used = sorted({gene["cds"]["translation_table"] for gene in added})
    summary = {"predicted_genes": read["coding_genes"], "non_coding_genes_ignored": read["non_coding_genes"],
               **counts, "cds_status": dict(sorted(cds_status.items())), "transferred_genes": len(transferred)}
    write_gene_models(directory / GENE_MODELS_FILE, directory / "transferred_genes.gff3", contigs, added)
    atomic_write_json(directory / MAP_LAYER_FILE, map_layer(added, contigs, evidence))
    data = {"format": FORMAT, "job_id": job_id, "reference_accession": payload.get("reference_accession"),
            "coordinate_system": "1-based-inclusive", "status": "completed", "policy": POLICY,
            "genetic_code": {"policy": GENETIC_CODE_POLICY, "upload_default": default_code, "used": used,
                             "by_sequence": {name: code for name, code in codes.items() if code != default_code}},
            "summary": summary, "run": run,
            "inputs": {"genes_json_sha256": sha256_file(genes_path), "helixer_gff3_sha256": sha256_file(raw_gff3)},
            "merged_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "genes": added, "evidence": evidence}
    # Written last: the step's completion marker.
    atomic_write_json(directory / DATA_FILE, data)
    return summary
