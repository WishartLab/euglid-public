"""Protein-level candidate placements from miniprot hits.

The nucleotide track (``submission_genes``) reaches roughly as far as the
whole-genome alignment does. Coding sequence stays recognisable long after the
surrounding DNA has diverged, so aligning the reference's proteins places
conserved genes on more distant uploads and on contigs the nucleotide alignment
split or skipped. Both tracks describe candidate homologous loci transferred
from the reference; neither is de novo prediction.
"""
from collections import defaultdict
from functools import lru_cache
import json
from pathlib import Path

from services.submission_genes import STANDARD_CODE, genetic_code, protein_cds

PROTEIN_POLICY = {"min_identity": 0.5, "min_coverage": 0.8,
                  "ambiguous_score_ratio": 0.95, "method": "miniprot-protein-strand-cds-v4",
                  "min_reciprocal_cds_overlap": 0.8,
                  "protein_only_span": "coding span extended by the reference gene's untranslated lengths",
                  "genetic_code": "each protein aligned under its reference gene's NCBI genetic code"}
SPAN_SOURCE = "protein_alignment_and_reference_untranslated_lengths"
# Several reference genes can land on one upload locus: a polyploid reference
# (Camelina against Arabidopsis) or a gene family places each of its copies on
# the upload's single copy. One gene holds the locus; the others are listed on it.
LOCUS_POLICY = {"method": "one-gene-per-locus-v1", "min_cds_overlap_of_shorter": 0.5,
                "same_locus": "coding models on one sequence and strand sharing at least half of the shorter one",
                "kept": "the gene the nucleotide alignment placed, then one whose protein placement agrees with it, "
                        "then the higher protein alignment score, then the lower reference gene id"}
_LOCUS_BIN = 100_000

_GENE_FIELDS = ("gene_id", "name", "type", "product", "protein_accession", "uniprot_accession")


def index_genes(path: Path) -> dict[int, dict]:
    """Every reference gene by row id, including genes on contigs absent from
    the local reference FASTA: a protein can still place them on the upload."""
    index = {}
    with path.open() as file:
        for line in file:
            gene = json.loads(line)
            index[gene["id"]] = gene
    return index


def protein_sets(protein_fasta: Path, gene_index: dict[int, dict], work_dir: Path) -> list[tuple[int, Path, int]]:
    """The reference proteins as ``[(translation_table, fasta, count), ...]``
    for miniprot, split by their genes' genetic code, the largest set first.

    miniprot translates the upload under one code per run, and under the
    standard code a mitochondrial TGA (tryptophan there) is a stop codon.
    Aligned to their own genome, S288C's 19 mitochondrial proteins showed 3 to
    10 in-frame stops each, two frameshifts and three shortened alignments
    that miniprot ``-T 3`` (the yeast mitochondrial code) does not show, and
    each such stop made an intact gene read as a premature stop. Codes that
    translate every codon alike, such as the standard and plastid (11) codes,
    share a set. When one set holds every protein the FASTA is used as it is.
    """
    def table_of(header: str) -> int:
        protein_id = header[1:].split(maxsplit=1)[0] if header[1:].strip() else ""
        gene = gene_index.get(int(protein_id)) if protein_id.isdigit() else None
        return (gene or {}).get("transl_table") or STANDARD_CODE

    groups = defaultdict(list)  # translation -> the table of each of its proteins
    with protein_fasta.open() as fasta:
        for line in fasta:
            if line.startswith(">"):
                table = table_of(line)
                groups[_translation(table)].append(table)
    ordered = sorted(groups.values(), key=lambda members: (-len(members), min(members)))
    if len(ordered) <= 1:
        return [(min(ordered[0]) if ordered else STANDARD_CODE, protein_fasta, len(ordered[0]) if ordered else 0)]

    # Each set runs under the lowest table number among its proteins' codes.
    paths = {translation: work_dir / f"reference_proteins.T{min(members)}.faa"
             for translation, members in groups.items()}
    outputs = {translation: path.open("w") for translation, path in paths.items()}
    try:
        with protein_fasta.open() as fasta:
            for line in fasta:
                if line.startswith(">"):
                    out = outputs[_translation(table_of(line))]
                out.write(line)
    finally:
        for out in outputs.values():
            out.close()
    return [(min(members), paths[_translation(members[0])], len(members)) for members in ordered]


@lru_cache(maxsize=None)
def _translation(table: int):
    """What a genetic code does to every codon: equal for codes that differ
    only in their alternative start codons."""
    forward, stops, _starts = genetic_code(table)
    return tuple(sorted(forward.items())), stops


def _placement(hit) -> dict:
    return {
        "contig": hit.contig, "start": hit.start, "stop": hit.stop,
        "strand": 1 if hit.strand == "+" else -1,
        "identity": round(hit.identity, 4), "positive": round(hit.positive, 4),
        "coverage": round(hit.coverage, 4), "score": hit.score,
        "frameshifts": hit.frameshifts, "stop_codons": hit.stop_codons,
        "cds": sorted(hit.cds),
    }


def place_proteins(hits_by_protein: dict) -> tuple[dict[int, dict], dict[int, list[dict]]]:
    """Choose one placement per protein.

    Returns ``(placements, ambiguous)`` keyed by reference gene id. The primary
    hit must clear identity and protein-coverage floors. A runner-up scoring
    nearly as well is a paralogue or duplicated locus the alignment cannot tell
    apart; every such near-tie is returned under ``ambiguous`` so the loci are
    reported rather than asserted at one place or silently dropped.
    """
    placements = {}
    ambiguous = {}
    ratio = PROTEIN_POLICY["ambiguous_score_ratio"]
    for protein, hits in hits_by_protein.items():
        try:
            gene_id = int(protein)
        except ValueError as exc:
            raise ValueError(f"miniprot query name is not a reference gene id: {protein!r}") from exc
        best = hits[0]
        if best.rank != 1 or best.identity < PROTEIN_POLICY["min_identity"] \
                or best.coverage < PROTEIN_POLICY["min_coverage"]:
            continue
        ties = [hit for hit in hits[1:] if best.score > 0 and hit.score >= ratio * best.score]
        if ties:
            ambiguous[gene_id] = [_placement(hit) for hit in (best, *ties)]
            continue
        placements[gene_id] = _placement(best)
    return placements, ambiguous


def reference_untranslated(reference: dict) -> tuple[int, int] | None:
    """The reference gene's 5' and 3' untranslated lengths in bases of its own
    sequence, introns included: from its span (the representative transcript,
    as Rails exports it) to its first and last coding base. None without a
    coding model, or when the coding model leaves the span."""
    cds = reference.get("cds")
    if not cds:
        return None
    low = min(start for start, _ in cds) - reference["start"]
    high = reference["stop"] - max(stop for _, stop in cds)
    if low < 0 or high < 0:
        return None
    return (low, high) if reference["strand"] == 1 else (high, low)


def protein_only_span(placement: dict, reference: dict, contig_length: int | None) -> tuple[int, int, dict | None]:
    """A protein-only gene's span on the upload: miniprot places only the
    coding sequence, so its ends are extended by the reference gene's
    untranslated lengths, oriented by the placement's strand and kept on the
    sequence. Returns ``(start, stop, span)``; ``span`` records the coding span
    and the bases added at each end, or is None when nothing could be added.
    The ends are estimates: no alignment supports them."""
    start, stop = placement["start"], placement["stop"]
    untranslated = reference_untranslated(reference)
    if untranslated is None or not contig_length or untranslated == (0, 0):
        return start, stop, None
    five, three = untranslated
    before, after = (five, three) if placement["strand"] == 1 else (three, five)
    extended_start, extended_stop = max(1, start - before), min(contig_length, stop + after)
    added_before, added_after = start - extended_start, extended_stop - stop
    added_five, added_three = ((added_before, added_after) if placement["strand"] == 1
                               else (added_after, added_before))
    return extended_start, extended_stop, {
        "source": SPAN_SOURCE, "coding_start": start, "coding_stop": stop,
        "five_prime_bases": added_five, "three_prime_bases": added_three,
        "reference_five_prime_bases": five, "reference_three_prime_bases": three}


def _protein_only_gene(gene_id: int, placement: dict, reference: dict, contig_length: int | None) -> dict:
    start, stop, span = protein_only_span(placement, reference, contig_length)
    return {
        "reference_id": gene_id,
        **{field: reference.get(field) for field in _GENE_FIELDS},
        "contig": placement["contig"], "start": start,
        "stop": stop, "strand": placement["strand"], "span": span,
        "reference_contig": reference["contig"], "reference_start": reference["start"],
        "reference_stop": reference["stop"], "reference_strand": reference["strand"],
        "coverage": None, "identity": None, "mapq": None,
        "transl_table": reference.get("transl_table", 1),
        "cds": protein_cds(placement),
        "evidence": ["protein"], "protein": {**placement, "agrees_with_nucleotide": None},
    }


def merge_evidence(nucleotide_genes: list[dict], nucleotide_ambiguous: list[dict],
                   placements: dict[int, dict], protein_ambiguous: dict[int, list[dict]],
                   gene_index: dict[int, dict], contig_lengths: dict[str, int] | None = None,
                   ) -> tuple[list[dict], list[dict]]:
    """Combine both tracks into ``(genes, ambiguous)``.

    A nucleotide candidate keeps its coordinates; the protein placement is
    recorded beside it with whether the two agree on the locus, and supplies
    the CDS model when the reference has none. A gene placed only by its protein
    enters with the protein's coding coordinates, extended by the reference's
    untranslated lengths (``protein_only_span``; ``contig_lengths`` keeps them
    on the upload), and no nucleotide span statistics. A
    gene with several qualifying loci in one track and none in the other is
    listed under ``ambiguous`` with every locus; one placed uniquely by either
    track stays a candidate and notes which track found it ambiguous.
    """
    genes = []
    seen = set()
    for gene in nucleotide_genes:
        seen.add(gene["reference_id"])
        merged = {**gene, "evidence": ["nucleotide"], "protein": None}
        placement = placements.get(gene["reference_id"])
        if placement is not None:
            agreement = track_agreement(gene, placement)
            agrees = agreement["agrees"]
            merged["evidence"] = ["nucleotide", "protein"]
            merged["protein"] = {**placement, "agrees_with_nucleotide": agrees, "agreement": agreement}
            if agrees and gene.get("cds") is None:
                merged["cds"] = protein_cds(placement)
        elif gene["reference_id"] in protein_ambiguous:
            merged["ambiguous_in"] = ["protein"]
        genes.append(merged)
    nucleotide_ambiguous_ids = {gene["reference_id"] for gene in nucleotide_ambiguous}
    for gene_id, placement in placements.items():
        if gene_id in seen:
            continue
        reference = gene_index.get(gene_id)
        if reference is None:
            raise ValueError(f"miniprot placed a protein for unknown reference gene {gene_id}")
        gene = _protein_only_gene(gene_id, placement, reference, (contig_lengths or {}).get(placement["contig"]))
        if gene_id in nucleotide_ambiguous_ids:
            gene["ambiguous_in"] = ["nucleotide"]
        genes.append(gene)
        seen.add(gene_id)
    genes.sort(key=lambda g: (g["contig"], g["start"], g["reference_id"]))

    ambiguous = {}
    for entry in nucleotide_ambiguous:
        if entry["reference_id"] not in seen:
            ambiguous[entry["reference_id"]] = {**entry, "placements": list(entry["placements"])}
    for gene_id, loci in protein_ambiguous.items():
        if gene_id in seen:
            continue
        reference = gene_index.get(gene_id)
        if reference is None:
            raise ValueError(f"miniprot placed a protein for unknown reference gene {gene_id}")
        entry = ambiguous.setdefault(gene_id, {
            "reference_id": gene_id,
            **{field: reference.get(field) for field in _GENE_FIELDS},
            "reference_contig": reference["contig"], "reference_start": reference["start"],
            "reference_stop": reference["stop"], "placements": [],
        })
        entry["placements"].extend(
            {"evidence": "protein", **{k: v for k, v in locus.items() if k != "cds"}} for locus in loci
        )
    for entry in ambiguous.values():
        entry["placements"].sort(key=lambda p: (p["evidence"], p["contig"], p["start"]))
        entry["evidence"] = sorted({p["evidence"] for p in entry["placements"]})
    return genes, sorted(ambiguous.values(), key=lambda g: g["reference_id"])


def _locus_strength(gene: dict) -> tuple:
    protein = gene.get("protein") or {}
    here = bool(protein) and protein.get("agrees_with_nucleotide") is not False
    return ("nucleotide" in gene["evidence"], here, (protein.get("score") or 0) if here else 0,
            (gene.get("identity") or 0) * (gene.get("coverage") or 0), -gene["reference_id"])


def one_gene_per_locus(genes: list[dict]) -> tuple[list[dict], list[dict]]:
    """Keep one gene where several reference genes land on one upload locus.

    Returns ``(genes, shared)``. Genes are taken strongest first
    (``LOCUS_POLICY["kept"]``); one whose coding model shares at least half of
    the shorter model with a gene already kept, on the same sequence and strand,
    gives way to it. The kept gene lists those under ``also_matches``, and each
    is returned in ``shared`` with where it matched and the gene holding that
    locus, so no reference gene disappears. A gene is compared with kept genes
    only, never through a chain of dropped ones. Genes without a coding model
    keep their placements."""
    kept, kept_ids, bins = [], set(), defaultdict(list)
    matches, shared = defaultdict(list), []
    coding = [gene for gene in genes if (gene.get("cds") or {}).get("segments")]
    length = lambda segments: sum(stop - start + 1 for start, stop in segments)
    for gene in sorted(coding, key=_locus_strength, reverse=True):
        segments = gene["cds"]["segments"]
        low, high = min(a for a, _ in segments), max(b for _, b in segments)
        key = (gene["contig"], gene["strand"])
        spanned = range(low // _LOCUS_BIN, high // _LOCUS_BIN + 1)
        holder, most = None, 0
        for other in {id(g): g for index in spanned for g in bins[key, index]}.values():
            theirs = other["cds"]["segments"]
            overlap = sum(max(0, min(b, d) - max(a, c) + 1) for a, b in segments for c, d in theirs)
            if overlap > most and overlap >= LOCUS_POLICY["min_cds_overlap_of_shorter"] * min(length(segments), length(theirs)):
                holder, most = other, overlap
        if holder is None:
            kept.append(gene)
            kept_ids.add(gene["reference_id"])
            for index in spanned:
                bins[key, index].append(gene)
            continue
        protein = gene.get("protein") or {}
        matches[holder["reference_id"]].append({
            "reference_id": gene["reference_id"],
            **{field: gene.get(field) for field in ("gene_id", "name", "product", "protein_accession")},
            "reference_contig": gene.get("reference_contig"), "reference_start": gene.get("reference_start"),
            "reference_stop": gene.get("reference_stop"), "evidence": gene["evidence"],
            "protein_identity": protein.get("identity"), "protein_coverage": protein.get("coverage")})
        shared.append({
            "reference_id": gene["reference_id"], **{field: gene.get(field) for field in _GENE_FIELDS},
            "reference_contig": gene.get("reference_contig"), "reference_start": gene.get("reference_start"),
            "reference_stop": gene.get("reference_stop"),
            "contig": gene["contig"], "start": gene["start"], "stop": gene["stop"], "strand": gene["strand"],
            "evidence": gene["evidence"], "cds": {"status": "not_assessed"},
            "reason": "locus_held_by_another_reference_gene",
            "locus_gene": {"reference_id": holder["reference_id"], "name": holder.get("name")}})
    resolved = [({**gene, "also_matches": matches[gene["reference_id"]]} if gene["reference_id"] in matches else gene)
                for gene in genes if gene["reference_id"] in kept_ids or not (gene.get("cds") or {}).get("segments")]
    return resolved, sorted(shared, key=lambda g: g["reference_id"])


def evidence_counts(genes: list[dict]) -> dict[str, int]:
    counts = defaultdict(int)
    for gene in genes:
        counts["+".join(gene["evidence"])] += 1
    return {"nucleotide": counts["nucleotide"], "protein": counts["protein"],
            "nucleotide+protein": counts["nucleotide+protein"]}


def track_agreement(gene, placement):
    """Strand plus reciprocal CDS overlap; span containment when no CDS exists."""
    same_contig = placement["contig"] == gene["contig"]
    same_strand = placement["strand"] == gene["strand"]
    nucleotide = (gene.get("cds") or {}).get("segments")
    protein = placement.get("cds") or []
    # Local import avoids the report -> projection -> protein cycle.
    from services.assembly_report import union, interval_length
    left = union([(a - 1, b) for a, b in nucleotide or [[gene["start"], gene["stop"]]]])
    right = union([(a - 1, b) for a, b in protein])
    overlap = sum(max(0, min(b, d) - max(a, c)) for a, b in left for c, d in right) if same_contig else 0
    n, p = interval_length(left), interval_length(right)
    nf, pf = overlap / n if n else 0, overlap / p if p else 0
    threshold = PROTEIN_POLICY["min_reciprocal_cds_overlap"]
    agrees = same_contig and same_strand and pf >= threshold and (not nucleotide or nf >= threshold)
    return {"agrees": agrees, "same_contig": same_contig, "same_strand": same_strand,
            "nucleotide_cds_fraction": nf if nucleotide else None, "protein_cds_fraction": pf,
            "basis": "reciprocal_cds_overlap" if nucleotide else "protein_cds_within_gene_span",
            "threshold": threshold}
