"""Gene-order synteny: collinear runs of transferred genes (services/gene_order.py)."""
from services.gene_order import GENE_ORDER_POLICY, gene_order_blocks, gene_order_section

LENGTHS = {"ref1": 100_000, "ref2": 100_000}


def gene(rid, ref_contig, ref_start, contig, start, *, identity=0.8, protein=0.6):
    """A transferred gene 1 kb long on both genomes."""
    return {"reference_id": rid, "reference_contig": ref_contig, "reference_start": ref_start,
            "reference_stop": ref_start + 999, "contig": contig, "start": start, "stop": start + 999,
            "identity": identity, "protein": {"identity": protein} if protein is not None else None}


def reference_genes(contig, count, spacing=2_000):
    return [(i, contig, 1 + i * spacing) for i in range(count)]


def test_collinear_genes_form_one_block_in_either_orientation():
    forward = [gene(i, "ref1", start, "up1", 1 + i * 3_000) for i, _, start in reference_genes("ref1", 6)]
    [block] = gene_order_blocks(forward, LENGTHS)
    assert block["target"] == {"chr": "ref1", "start": 1, "end": 11_000}
    assert block["query"] == {"chr": "up1", "start": 1, "end": 16_000}
    assert (block["strand"], block["genes"], block["length"], block["source"]) == ("+", 6, 16_000, "gene_order")
    assert block["pident"] == 60.0, "protein identity, as a percentage"

    # The same genes in the opposite order along the upload: an inverted block.
    reverse = [gene(i, "ref1", start, "up1", 1 + (5 - i) * 3_000) for i, _, start in reference_genes("ref1", 6)]
    [block] = gene_order_blocks(reverse, LENGTHS)
    assert block["strand"] == "-" and block["genes"] == 6


def test_a_jump_a_turn_or_another_reference_sequence_starts_a_new_block():
    genes = [gene(i, "ref1", 1 + i * 2_000, "up1", 1 + i * 3_000) for i in range(4)]       # ranks 0-3
    genes += [gene(10 + i, "ref1", 1 + (10 + i) * 2_000, "up1", 20_000 + i * 3_000) for i in range(3)]  # 6 genes skipped
    genes += [gene(20 + i, "ref2", 1 + i * 2_000, "up1", 40_000 + i * 3_000) for i in range(3)]       # another sequence
    # Placeholders that give the skipped reference genes their ranks.
    genes += [gene(4 + i, "ref1", 1 + (4 + i) * 2_000, "up9", 1 + i * 3_000) for i in range(6)]
    blocks = [b for b in gene_order_blocks(genes, LENGTHS) if b["query"]["chr"] == "up1"]
    assert [(b["target"]["chr"], b["genes"]) for b in blocks] == [("ref1", 4), ("ref1", 3), ("ref2", 3)]


def test_short_runs_and_genes_off_the_local_reference_are_left_out():
    genes = [gene(i, "ref1", 1 + i * 2_000, "up1", 1 + i * 3_000) for i in range(2)]          # too short
    genes += [gene(10 + i, "scaffold_x", 1 + i * 2_000, "up2", 1 + i * 3_000) for i in range(5)]  # not in the FASTA
    assert gene_order_blocks(genes, LENGTHS) == []
    assert GENE_ORDER_POLICY["min_genes"] == 3


def test_nucleotide_identity_stands_in_where_no_protein_placed():
    genes = [gene(i, "ref1", 1 + i * 2_000, "up1", 1 + i * 3_000, identity=0.9, protein=None) for i in range(3)]
    assert gene_order_blocks(genes, LENGTHS)[0]["pident"] == 90.0


def test_the_view_opens_on_gene_order_only_for_divergent_pairs():
    genes = [gene(i, "ref1", start, "up1", 1 + i * 3_000) for i, _, start in reference_genes("ref1", 5)]
    withheld = gene_order_section(genes, LENGTHS, {"estimated_ani": None})
    assert (withheld["default"], withheld["genes"], withheld["genes_in_blocks"]) == ("gene_order", 5, 5)
    assert "too few k-mers" in withheld["reason"]
    distant = gene_order_section(genes, LENGTHS, {"estimated_ani": 0.84})
    assert distant["default"] == "gene_order" and "84.0%" in distant["reason"]
    assert gene_order_section(genes, LENGTHS, {"estimated_ani": 0.97})["default"] == "alignment"
    assert gene_order_section(genes, LENGTHS, None)["default"] == "alignment", "an ungated run has no estimate"
    # Without an estimate, the alignment's own coverage decides.
    sparse = gene_order_section(genes, LENGTHS, None, aligned_fraction=0.26)
    assert sparse["default"] == "gene_order" and "covers 26% of the upload" in sparse["reason"]
    assert gene_order_section(genes, LENGTHS, None, aligned_fraction=0.6)["default"] == "alignment"
    assert gene_order_section(genes, LENGTHS, {"estimated_ani": 0.99}, aligned_fraction=0.26)["default"] == "alignment", \
        "a close estimate wins: repeat-rich genomes align little but are close"
    assert gene_order_section(genes[:2], LENGTHS, {"estimated_ani": None})["default"] == "alignment", "no blocks"
