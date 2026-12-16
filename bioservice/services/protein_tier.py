"""The protein tier of reference matching, for uploads with no close reference.

At k=31 two genomes about 85% identical share well under 1% of their DNA
k-mers, so below the ANI floor (``settings.sourmash_ani_min_containment``) the
DNA ranking among distant references is close to arbitrary. Proteins diverge
more slowly than DNA, and an amino-acid k-mer survives synonymous changes, so
the tier ranks references by the share of each one's proteome k-mers found in
the upload's six-frame translation (``containment``).

How much of a proteome a relative holds varies by lineage (two bird orders
share more than two yeast genera), so no one containment means a rank.
Instead each offered reference is compared with its own relatives: the upload
likely shares a rank with the reference when it holds at least as much of the
reference's proteome as the ``rank_quantile`` of the reference's relatives at
that rank do (references sharing exactly that rank with it, counting those
sharing no k-mer as 0). On the collection itself, leave-one-out, such claims
were right in 90-99% of cases (FASTA_PIPELINE.md, "Protein tier").
"""
from __future__ import annotations

LINEAGE_RANKS = ("species", "genus", "family", "order", "class", "phylum", "kingdom")

PROTEIN_TIER_POLICY = {
    "method": "proteome-containment-v1",
    # Matches pipelines/sourmash_signature.py's PROTEOME_SKETCH.
    "sketch": {"moltype": "protein", "ksize": 10, "scaled": 200},
    "rank_quantile": 0.25,
    "ranks": ["genus", "family", "order", "class", "phylum"],
}


def shared_depth(lineage, other):
    """Index in LINEAGE_RANKS of the deepest rank two lineages share, or None."""
    if not lineage or not other:
        return None
    return next((i for i, rank in enumerate(LINEAGE_RANKS) if lineage.get(rank) and lineage[rank] == other.get(rank)),
                None)


def likely_shared_rank(containment, accession, profile, lineages, policy=PROTEIN_TIER_POLICY):
    """``(rank, taxon)`` the upload likely shares with reference ``accession``, or
    ``(None, None)``. ``profile`` maps each other reference to how much of this
    one's proteome it holds; ``lineages`` maps every reference to its lineage."""
    lineage = lineages.get(accession)
    by_depth = {}
    for other, other_lineage in lineages.items():
        depth = shared_depth(lineage, other_lineage) if other != accession else None
        if depth is not None:
            by_depth.setdefault(depth, []).append(profile.get(other, 0.0))
    for rank in policy["ranks"]:
        values = sorted(by_depth.get(LINEAGE_RANKS.index(rank), []))
        if values and containment >= values[min(len(values) - 1, int(policy["rank_quantile"] * len(values)))]:
            return rank, lineage.get(rank)
    return None, None


def rerank(dna_ranked, protein, catalogue):
    """The candidates ranked by proteome containment.

    ``dna_ranked`` is the DNA ranking (MatchCandidates, best first); ``protein``
    maps accession to the SourmashMatch of that reference's proteome sketch
    (``reference_containment`` is the share of its k-mers in the upload), or
    None when they share no k-mer; ``catalogue`` maps accession to a
    MatchCandidate with no DNA score, for references the DNA search found
    nothing in common with. References without a proteome sketch follow in
    their DNA order.
    """
    by_accession = {candidate.accession: candidate for candidate in dna_ranked}
    scored = []
    for accession, match in protein.items():
        candidate = by_accession.get(accession) or catalogue.get(accession)
        if candidate is None or match is None:
            continue
        scored.append(candidate.model_copy(update={
            "ranked_by": "protein", "protein_containment": match.reference_containment,
            "protein_shared_hashes": match.shared_hashes, "protein_reference_hashes": match.reference_hashes}))
    scored.sort(key=lambda c: (-c.protein_containment, c.accession))
    placed = {candidate.accession for candidate in scored}
    rest = [c.model_copy(update={"ranked_by": "dna"}) for c in dna_ranked if c.accession not in placed]
    ranked = scored + rest
    counts = {}
    for candidate in scored:
        counts[candidate.protein_containment] = counts.get(candidate.protein_containment, 0) + 1
    for i, candidate in enumerate(ranked):
        update = {"rank": i + 1}
        if candidate.ranked_by == "protein":
            following = ranked[i + 1] if i + 1 < len(ranked) else None
            update["tied_candidates"] = counts[candidate.protein_containment]
            update["score_gap_to_next"] = (candidate.protein_containment - following.protein_containment
                                           if following is not None and following.ranked_by == "protein" else None)
        ranked[i] = candidate.model_copy(update=update)
    return ranked


def with_ranks(ranked, profiles, lineages, policy=PROTEIN_TIER_POLICY):
    """``ranked`` with the likely shared rank set on each protein-ranked
    candidate that has a profile (``profiles``: accession to its profile)."""
    out = []
    for candidate in ranked:
        if candidate.ranked_by == "protein" and candidate.accession in profiles:
            rank, taxon = likely_shared_rank(candidate.protein_containment, candidate.accession,
                                             profiles[candidate.accession], lineages, policy)
            candidate = candidate.model_copy(update={"likely_shared_rank": rank, "likely_shared_taxon": taxon})
        out.append(candidate)
    return out
