"""Gene-order synteny: collinear runs of the genes transferred to the upload.

Below about 90% identity the whole-genome alignment fragments: on
Saccharomyces eubayanus against S. cerevisiae S288C (about 84% at aligned bases,
23 October 2026) minimap2 asm20 aligned 26% of the upload in 1,502 pieces, while
the reference's proteins still placed 5,442 of its 6,477 genes. Their order
shows what the alignment cannot: 43 collinear blocks held 96% of the
transferred genes.

A block is a run of transferred genes along one upload sequence whose
reference genes lie on one reference sequence in steadily rising (or falling)
order, at most ``max_gap_genes`` reference genes apart, with at least
``min_genes`` genes. Gaps are counted in reference genes, not bases, so the
rule reads the same in a compact yeast genome and a gene-sparse plant one.
Blocks take the shape of comparison.json's alignments (1-based inclusive, as
genes.json's coordinates are), so the Comparison view can draw them as it
draws alignments; ``pident`` is the
blocks' mean protein identity, or nucleotide identity where no protein placed.
"""
from __future__ import annotations

from collections import defaultdict

GENE_ORDER_POLICY = {
    "method": "gene-order-collinear-v1",
    "max_gap_genes": 5,
    "min_genes": 3,
    # Below this estimated identity, or when the sketch withheld one, the
    # Comparison view opens on gene order rather than on the alignment; so it
    # does, without an estimate (a comparison started without matching), when
    # the alignment covers less than this share of the upload. Close pairs
    # cover 60-99% (repeat-rich pea 60%), D. simulans 75%, S. eubayanus 26%.
    "default_below_ani": 0.90,
    "default_below_aligned_fraction": 0.5,
}


def _identity(gene):
    protein = gene.get("protein") or {}
    if protein.get("identity") is not None:
        return protein["identity"]
    return gene.get("identity")


def gene_order_blocks(genes, target_lengths, policy=GENE_ORDER_POLICY):
    """Collinear blocks of ``genes`` (genes.json candidates, 1-based inclusive)
    on reference sequences in ``target_lengths``."""
    placed = [g for g in genes if g.get("reference_contig") in target_lengths]
    # Each reference gene's rank along its reference sequence.
    by_reference = defaultdict(list)
    for gene in placed:
        by_reference[gene["reference_contig"]].append((gene["reference_start"], gene["reference_id"]))
    rank = {gene_id: i for genes_on in by_reference.values() for i, (_, gene_id) in enumerate(sorted(genes_on))}

    groups = defaultdict(list)
    for gene in placed:
        groups[(gene["contig"], gene["reference_contig"])].append(gene)
    runs = []
    for group in groups.values():
        group.sort(key=lambda gene: (gene["start"], gene["stop"], gene["reference_id"]))
        run = []
        for gene in group:
            if run:
                step = rank[gene["reference_id"]] - rank[run[-1]["reference_id"]]
                direction = 0 if len(run) < 2 else (
                    1 if rank[run[-1]["reference_id"]] > rank[run[-2]["reference_id"]] else -1)
                if not (0 < abs(step) <= policy["max_gap_genes"] and step * direction >= 0):
                    if len(run) >= policy["min_genes"]:
                        runs.append(run)
                    run = []
            run.append(gene)
        if len(run) >= policy["min_genes"]:
            runs.append(run)

    blocks = []
    for run in sorted(runs, key=lambda r: (r[0]["contig"], r[0]["start"])):
        identities = [i for i in (_identity(gene) for gene in run) if i is not None]
        query = (run[0]["contig"], min(g["start"] for g in run), max(g["stop"] for g in run))
        target = (run[0]["reference_contig"], min(g["reference_start"] for g in run),
                  max(g["reference_stop"] for g in run))
        blocks.append({
            "id": f"g{len(blocks)}",
            "target": {"chr": target[0], "start": target[1], "end": target[2]},
            "query": {"chr": query[0], "start": query[1], "end": query[2]},
            "strand": "+" if rank[run[-1]["reference_id"]] > rank[run[0]["reference_id"]] else "-",
            "pident": round(100 * sum(identities) / len(identities), 2) if identities else None,
            "length": query[2] - query[1] + 1,
            "genes": len(run),
            "source": "gene_order",
        })
    return blocks


def gene_order_section(genes, target_lengths, selected_candidate=None, aligned_fraction=None,
                       policy=GENE_ORDER_POLICY):
    """comparison.json's ``gene_order``: the blocks, how many genes they hold,
    and which view the Comparison tab opens on, with why. ``aligned_fraction``
    is the share of the upload the alignment covers."""
    blocks = gene_order_blocks(genes, target_lengths, policy)
    ani = (selected_candidate or {}).get("estimated_ani", "unknown")
    if ani is None:
        default, reason = "gene_order", ("the reference shares too few k-mers with the upload for an identity "
                                         "estimate, so the whole-genome alignment covers little of it")
    elif ani != "unknown" and ani < policy["default_below_ani"]:
        default, reason = "gene_order", (f"the estimated identity, {ani:.1%}, is below "
                                         f"{policy['default_below_ani']:.0%}, where the whole-genome alignment fragments")
    elif ani == "unknown" and aligned_fraction is not None and aligned_fraction < policy["default_below_aligned_fraction"]:
        default, reason = "gene_order", (f"the whole-genome alignment covers {aligned_fraction:.0%} of the upload, "
                                         "too little to show its synteny")
    else:
        default, reason = "alignment", "the genomes are close enough for the whole-genome alignment"
    if not blocks:
        default = "alignment"
    return {"policy": policy, "blocks": blocks, "genes": len(genes),
            "genes_in_blocks": sum(block["genes"] for block in blocks), "default": default, "reason": reason}
