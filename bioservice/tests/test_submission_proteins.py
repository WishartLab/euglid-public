"""Protein-track tests: miniprot GFF parsing, placement policy, evidence merge.

The parser and policy tests use captured miniprot 0.18 output. The alignment
test runs the real binary on a synthetic spliced gene and skips when miniprot
is not installed.
"""
import os
import random
import subprocess
from pathlib import Path

import pytest

from services.submission_genes import reverse_complement, translate
from services.submission_proteins import (
    LOCUS_POLICY, PROTEIN_POLICY, SPAN_SOURCE, evidence_counts, index_genes, merge_evidence, one_gene_per_locus,
    place_proteins, protein_only_span, protein_sets, reference_untranslated,
)
from tools import miniprot as mp

GFF = """##gff-version 3
##PAF\t42\t200\t0\t200\t+\tctg1\t2907\t1000\t1904\t600\t600\t0\tAS:i:1013\tms:i:1058\tnp:i:200\tfs:i:0\tst:i:0\tda:i:0\tdo:i:0\tcg:Z:100M304N100M
ctg1\tminiprot\tmRNA\t1001\t1907\t1058\t+\t.\tID=MP000001;Rank=1;Identity=1.0000;Positive=1.0000;Target=42 1 200
ctg1\tminiprot\tCDS\t1001\t1300\t525\t+\t0\tParent=MP000001;Rank=1;Identity=1.0000;Target=42 1 100
ctg1\tminiprot\tCDS\t1605\t1907\t533\t+\t0\tParent=MP000001;Rank=1;Identity=1.0000;Target=42 101 200
ctg1\tminiprot\tstop_codon\t1905\t1907\t0\t+\t0\tParent=MP000001;Rank=1
##PAF\t42\t200\t0\t180\t-\tctg2\t5000\t100\t700\t400\t600\t0\tAS:i:900\tms:i:950\tnp:i:150\tfs:i:1\tst:i:2\tcg:Z:180M
ctg2\tminiprot\tmRNA\t101\t700\t950\t-\t.\tID=MP000002;Rank=2;Identity=0.7000;Positive=0.8000;Target=42 1 180
ctg2\tminiprot\tCDS\t101\t700\t950\t-\t0\tParent=MP000002;Rank=2;Identity=0.7000;Target=42 1 180
"""


def test_parse_pairs_paf_and_mrna_rows():
    hits = mp.parse_miniprot_gff_lines(GFF.splitlines())
    first, second = list(hits)
    assert (first.protein, first.protein_length, first.protein_start, first.protein_end) == ("42", 200, 1, 200)
    assert (first.contig, first.start, first.stop, first.strand, first.rank, first.score) == ("ctg1", 1001, 1907, "+", 1, 1058)
    assert first.identity == 1.0 and first.coverage == 1.0
    assert first.cds == [[1001, 1300], [1605, 1907]]
    assert (first.frameshifts, first.stop_codons) == (0, 0)
    # Frame defects come from the ##PAF tags, not the GFF row.
    assert (second.rank, second.frameshifts, second.stop_codons) == (2, 1, 2)
    assert second.coverage == pytest.approx(0.9)


def test_parse_rejects_an_unattributed_mrna_row():
    rows = [line for line in GFF.splitlines() if not line.startswith("##PAF")]
    with pytest.raises(ValueError, match="without its matching"):
        list(mp.parse_miniprot_gff_lines(rows))


def test_parse_file_groups_by_protein_sorted_by_rank(tmp_path):
    path = tmp_path / "p.gff"
    path.write_text(GFF)
    hits = mp.parse_miniprot_gff(path)
    assert [h.rank for h in hits["42"]] == [1, 2]
    assert mp.parse_miniprot_gff(tmp_path / "missing.gff") == {}


def _hit(**overrides):
    base = dict(protein="42", protein_length=200, protein_start=1, protein_end=200,
                contig="ctg1", start=1001, stop=1907, strand="+", rank=1, score=1000,
                identity=0.95, positive=0.98, frameshifts=0, stop_codons=0, cds=[[1001, 1907]])
    return mp.MiniprotHit(**{**base, **overrides})


def test_primary_hit_becomes_a_placement():
    placements, ambiguous = place_proteins({"42": [_hit(), _hit(rank=2, score=500, contig="ctg2")]})
    assert ambiguous == {}
    assert placements[42] == {
        "contig": "ctg1", "start": 1001, "stop": 1907, "strand": 1, "identity": 0.95,
        "positive": 0.98, "coverage": 1.0, "score": 1000, "frameshifts": 0, "stop_codons": 0,
        "cds": [[1001, 1907]],
    }


def test_weak_hits_are_dropped_and_near_ties_are_ambiguous():
    assert place_proteins({"42": [_hit(identity=0.4)]}) == ({}, {})
    assert place_proteins({"42": [_hit(protein_end=150)]}) == ({}, {})  # 75% coverage
    placements, ambiguous = place_proteins({
        "42": [_hit(), _hit(rank=2, score=960, contig="ctg2"), _hit(rank=3, score=300, contig="ctg3")],
    })
    assert placements == {}
    # Every near-tie is kept so the loci can be reported; the distant third is not.
    assert [p["contig"] for p in ambiguous[42]] == ["ctg1", "ctg2"]
    assert PROTEIN_POLICY["ambiguous_score_ratio"] == 0.95


def test_query_names_must_be_gene_ids():
    with pytest.raises(ValueError, match="not a reference gene id"):
        place_proteins({"sp|P1": [_hit(protein="sp|P1")]})


def test_a_protein_only_gene_takes_the_reference_untranslated_lengths_at_each_end():
    # 5' untranslated 100 bp before the CDS, 3' untranslated 50 bp after it (introns would count too)
    reference = {"contig": "ref1", "start": 1000, "stop": 2000, "strand": 1, "cds": [[1100, 1400], [1600, 1950]]}
    assert reference_untranslated(reference) == (100, 50)
    assert reference_untranslated({**reference, "strand": -1}) == (50, 100), "a minus-strand gene starts high"
    placed = {"contig": "up1", "start": 5000, "stop": 5650, "strand": 1, "coverage": 1.0,
              "cds": [[5000, 5300], [5500, 5650]]}

    start, stop, span = protein_only_span(placed, reference, 100_000)
    assert (start, stop) == (4900, 5700)
    assert span == {"source": SPAN_SOURCE, "coding_start": 5000, "coding_stop": 5650,
                    "five_prime_bases": 100, "three_prime_bases": 50,
                    "reference_five_prime_bases": 100, "reference_three_prime_bases": 50}
    # Placed on the upload's other strand, the 5' end is the high coordinate.
    assert protein_only_span({**placed, "strand": -1}, reference, 100_000)[:2] == (4950, 5750)
    # Kept on the sequence, with the bases actually added recorded.
    start, stop, span = protein_only_span({**placed, "start": 30}, reference, 5680)
    assert (start, stop) == (1, 5680)
    assert (span["five_prime_bases"], span["three_prime_bases"]) == (29, 30)
    assert (span["reference_five_prime_bases"], span["reference_three_prime_bases"]) == (100, 50)
    # Nothing is added without a coding model, untranslated sequence, a known length,
    # or when the coding model leaves the gene span.
    for other, length in (({**reference, "cds": None}, 100_000), ({**reference, "start": 1100, "stop": 1950}, 100_000),
                          (reference, None), ({**reference, "cds": [[900, 1950]]}, 100_000)):
        assert protein_only_span(placed, other, length) == (5000, 5650, None)


def test_merge_extends_only_protein_only_genes_and_orders_them_by_the_extended_span():
    index = {7: {"id": 7, "name": "N", "contig": "ref1", "start": 1, "stop": 900, "strand": 1, "cds": [[101, 800]]},
             8: {"id": 8, "name": "P", "contig": "ref1", "start": 1000, "stop": 2000, "strand": 1,
                 "cds": [[1100, 1950]]}}
    nucleotide = [{"reference_id": 7, "name": "N", "contig": "up1", "start": 150, "stop": 750, "strand": 1,
                   "cds": {"source": "reference_model", "segments": [[150, 750]]}}]
    placements = {8: {"contig": "up1", "start": 200, "stop": 1050, "strand": 1, "coverage": 1.0, "cds": [[200, 1050]]}}
    merged, _ = merge_evidence(nucleotide, [], placements, {}, index, contig_lengths={"up1": 5000})
    by_id = {g["reference_id"]: g for g in merged}
    assert (by_id[7]["start"], by_id[7]["stop"]) == (150, 750) and "span" not in by_id[7]
    assert (by_id[8]["start"], by_id[8]["stop"]) == (100, 1100) and by_id[8]["span"]["coding_start"] == 200
    assert by_id[8]["cds"]["segments"] == [[200, 1050]], "the coding model stays the alignment's"
    assert [g["reference_id"] for g in merged] == [8, 7]


def test_merge_attaches_agreement_and_adds_protein_only_genes(tmp_path):
    genes_path = tmp_path / "genes.jsonl"
    genes_path.write_text(
        '{"id": 42, "name": "A", "contig": "ref1", "start": 10, "stop": 90, "strand": 1, "product": "kinase"}\n'
        '{"id": 43, "name": "B", "contig": "unplaced_scaffold", "start": 5, "stop": 50, "strand": -1, '
        '"gene_id": 9, "type": "protein-coding", "uniprot_accession": "P1"}\n'
        '{"id": 44, "name": "C", "contig": "ref1", "start": 200, "stop": 300, "strand": 1}\n'
    )
    index = index_genes(genes_path)
    nucleotide = [
        {"reference_id": 42, "name": "A", "contig": "up1", "start": 100, "stop": 180, "strand": 1,
         "cds": {"source": "reference_model", "segments": [[100, 180]]}},
        {"reference_id": 44, "name": "C", "contig": "up1", "start": 400, "stop": 500, "strand": 1},
    ]
    placements = {
        42: {"contig": "up1", "start": 105, "stop": 175, "strand": 1, "coverage": 1.0, "cds": [[105, 175]]},  # overlaps A
        43: {"contig": "up2", "start": 10, "stop": 60, "strand": -1, "coverage": 0.9, "cds": [[10, 60]]},    # protein-only
    }

    merged, ambiguous = merge_evidence(nucleotide, [], placements, {}, index)

    assert ambiguous == []
    by_id = {g["reference_id"]: g for g in merged}
    assert by_id[42]["evidence"] == ["nucleotide", "protein"]
    assert by_id[42]["protein"]["agrees_with_nucleotide"] is True
    assert (by_id[42]["start"], by_id[42]["stop"]) == (100, 180)  # nucleotide coordinates win
    assert by_id[42]["cds"]["source"] == "reference_model"  # the reference model is kept when present
    assert by_id[44]["evidence"] == ["nucleotide"] and by_id[44]["protein"] is None
    protein_only = by_id[43]
    assert protein_only["evidence"] == ["protein"]
    assert (protein_only["contig"], protein_only["start"], protein_only["stop"], protein_only["strand"]) == ("up2", 10, 60, -1)
    assert (protein_only["name"], protein_only["gene_id"], protein_only["uniprot_accession"]) == ("B", 9, "P1")
    assert protein_only["reference_contig"] == "unplaced_scaffold"
    assert protein_only["coverage"] is None and protein_only["identity"] is None
    # The protein alignment is its coding model; 90% coverage means the ends are unknown.
    assert protein_only["cds"] == {"source": "protein_alignment", "segments": [[10, 60]], "missing_segments": 0,
                                   "reference_length": None, "incomplete": True}
    assert [g["reference_id"] for g in merged] == [42, 44, 43]
    assert evidence_counts(merged) == {"nucleotide": 1, "protein": 1, "nucleotide+protein": 1}


def test_agreeing_protein_placement_supplies_a_missing_cds_model():
    nucleotide = [{"reference_id": 1, "contig": "up1", "start": 1, "stop": 50, "strand": 1}]
    placement = {"contig": "up1", "start": 5, "stop": 40, "strand": 1, "coverage": 1.0, "cds": [[5, 40]]}
    merged, _ = merge_evidence(nucleotide, [], {1: placement}, {}, {})
    assert merged[0]["cds"] == {"source": "protein_alignment", "segments": [[5, 40]], "missing_segments": 0,
                                "reference_length": None, "incomplete": False}


def test_merge_disagreement_is_recorded_not_hidden():
    nucleotide = [{"reference_id": 1, "contig": "up1", "start": 1, "stop": 50, "strand": 1}]
    placement = {"contig": "up9", "start": 1, "stop": 50, "strand": 1, "coverage": 1.0, "cds": [[1, 50]]}
    merged, _ = merge_evidence(nucleotide, [], {1: placement}, {}, {})
    assert merged[0]["protein"]["agrees_with_nucleotide"] is False
    assert "cds" not in merged[0]  # a disagreeing placement does not lend its model


def test_ambiguous_loci_are_reported_per_track(tmp_path):
    genes_path = tmp_path / "genes.jsonl"
    genes_path.write_text(
        '{"id": 1, "name": "DUP1", "contig": "ref", "start": 1, "stop": 90, "strand": 1, "product": "duplicated"}\n'
        '{"id": 2, "name": "DUP2", "contig": "ref", "start": 100, "stop": 190, "strand": 1}\n'
        '{"id": 3, "name": "DUP3", "contig": "ref", "start": 200, "stop": 290, "strand": 1}\n'
    )
    index = index_genes(genes_path)
    nucleotide_ambiguous = [{
        "reference_id": 1, "name": "DUP1", "gene_id": None, "type": None, "product": "duplicated",
        "protein_accession": None, "uniprot_accession": None,
        "reference_contig": "ref", "reference_start": 1, "reference_stop": 90,
        "placements": [{"evidence": "nucleotide", "contig": "up1", "start": 1, "stop": 90, "strand": 1,
                        "coverage": 1.0, "identity": 0.99, "mapq": 60},
                       {"evidence": "nucleotide", "contig": "up2", "start": 1, "stop": 90, "strand": 1,
                        "coverage": 1.0, "identity": 0.98, "mapq": 60}],
    }, {
        "reference_id": 3, "name": "DUP3", "gene_id": None, "type": None, "product": None,
        "protein_accession": None, "uniprot_accession": None,
        "reference_contig": "ref", "reference_start": 200, "reference_stop": 290,
        "placements": [{"evidence": "nucleotide", "contig": "up1", "start": 200, "stop": 290, "strand": 1,
                        "coverage": 1.0, "identity": 0.99, "mapq": 60},
                       {"evidence": "nucleotide", "contig": "up3", "start": 200, "stop": 290, "strand": 1,
                        "coverage": 1.0, "identity": 0.99, "mapq": 60}],
    }]
    locus = {"strand": 1, "identity": 0.9, "positive": 0.95, "coverage": 1.0, "score": 900,
             "frameshifts": 0, "stop_codons": 0, "cds": [[1, 90]]}
    protein_ambiguous = {
        1: [{"contig": "up1", "start": 1, "stop": 90, **locus}, {"contig": "up2", "start": 1, "stop": 90, **locus}],
        2: [{"contig": "up1", "start": 100, "stop": 190, **locus}, {"contig": "up4", "start": 100, "stop": 190, **locus}],
    }
    # DUP3's protein places uniquely, so it stays a candidate and only notes the nucleotide ambiguity.
    placements = {3: {"contig": "up1", "start": 200, "stop": 290, **locus}}

    genes, ambiguous = merge_evidence([], nucleotide_ambiguous, placements, protein_ambiguous, index)

    assert [g["reference_id"] for g in genes] == [3]
    assert genes[0]["evidence"] == ["protein"] and genes[0]["ambiguous_in"] == ["nucleotide"]
    assert [a["reference_id"] for a in ambiguous] == [1, 2]
    dup1, dup2 = ambiguous
    assert dup1["evidence"] == ["nucleotide", "protein"] and dup1["product"] == "duplicated"
    assert [(p["evidence"], p["contig"]) for p in dup1["placements"]] == [
        ("nucleotide", "up1"), ("nucleotide", "up2"), ("protein", "up1"), ("protein", "up2"),
    ]
    assert "cds" not in dup1["placements"][2]
    assert dup2["evidence"] == ["protein"] and dup2["name"] == "DUP2"


def _copy(reference_id, segments, *, score, strand=1, contig="up1", nucleotide=False, agrees=None, name=None):
    """A merged candidate as merge_evidence returns it: placed by its protein,
    or by the DNA alignment too."""
    start, stop = segments[0][0], segments[-1][1]
    return {"reference_id": reference_id, "gene_id": str(1000 + reference_id), "name": name or f"g{reference_id}",
            "product": "kinase", "protein_accession": f"XP_{reference_id}", "contig": contig, "start": start,
            "stop": stop, "strand": strand, "reference_contig": f"sub{reference_id}", "reference_start": 10,
            "reference_stop": 900, "identity": 0.97 if nucleotide else None, "coverage": 1.0 if nucleotide else None,
            "cds": {"source": "reference_model" if nucleotide else "protein_alignment", "segments": segments},
            "evidence": ["nucleotide", "protein"] if nucleotide else ["protein"],
            "protein": {"contig": contig, "start": start, "stop": stop, "strand": strand, "identity": 0.9,
                        "coverage": 1.0, "score": score, "cds": segments, "agrees_with_nucleotide": agrees}}


def test_reference_copies_landing_on_one_locus_leave_one_gene_that_lists_the_others():
    # A polyploid reference: three copies of one gene, each best placed on the
    # upload's single copy. Beside them, genes that hold loci of their own.
    locus = [[1000, 1300], [1500, 1800]]
    genes = [_copy(1, locus, score=900), _copy(2, [[1003, 1300], [1500, 1797]], score=950),
             _copy(3, [[1000, 1300], [1500, 1700]], score=700),
             _copy(4, locus, score=990, strand=-1),             # the other strand
             _copy(5, locus, score=990, contig="up2"),          # another sequence
             _copy(6, [[1750, 2400]], score=990),               # shares under half of either coding model
             _copy(7, [[5000, 5600]], score=100)]
    kept, shared = one_gene_per_locus(genes)

    assert [g["reference_id"] for g in kept] == [2, 4, 5, 6, 7], "in the order given"
    by_id = {g["reference_id"]: g for g in kept}
    assert by_id[2]["also_matches"] == [
        {"reference_id": 1, "gene_id": "1001", "name": "g1", "product": "kinase", "protein_accession": "XP_1",
         "reference_contig": "sub1", "reference_start": 10, "reference_stop": 900, "evidence": ["protein"],
         "protein_identity": 0.9, "protein_coverage": 1.0},
        {"reference_id": 3, "gene_id": "1003", "name": "g3", "product": "kinase", "protein_accession": "XP_3",
         "reference_contig": "sub3", "reference_start": 10, "reference_stop": 900, "evidence": ["protein"],
         "protein_identity": 0.9, "protein_coverage": 1.0}]
    assert all("also_matches" not in by_id[i] for i in (4, 5, 6, 7))
    assert [(g["reference_id"], g["locus_gene"]) for g in shared] == [
        (1, {"reference_id": 2, "name": "g2"}), (3, {"reference_id": 2, "name": "g2"})]
    assert (shared[0]["contig"], shared[0]["start"], shared[0]["stop"], shared[0]["strand"]) == ("up1", 1000, 1800, 1)
    assert shared[0]["reason"] == "locus_held_by_another_reference_gene" and shared[0]["evidence"] == ["protein"]
    assert "also_matches" not in genes[1], "the merged candidates are not changed in place"
    assert LOCUS_POLICY["min_cds_overlap_of_shorter"] == 0.5


def test_the_gene_the_dna_alignment_placed_holds_its_locus_against_stronger_protein_matches():
    locus = [[1000, 1900]]
    # The DNA alignment, then a protein placement agreeing with it, outrank a
    # higher protein score: the upload's sequence itself names that gene.
    dna_only = {**_copy(1, locus, score=0, nucleotide=True), "evidence": ["nucleotide"], "protein": None}
    kept, shared = one_gene_per_locus([_copy(2, locus, score=2000), dna_only])
    assert [g["reference_id"] for g in kept] == [1] and [g["reference_id"] for g in shared] == [2]
    kept, shared = one_gene_per_locus([_copy(1, locus, score=500, nucleotide=True, agrees=False),
                                       _copy(2, locus, score=400, nucleotide=True, agrees=True)])
    assert [g["reference_id"] for g in kept] == [2] and kept[0]["also_matches"][0]["evidence"] == ["nucleotide", "protein"]
    # Equal support: the lower reference id, so a rerun gives the same gene.
    kept, _ = one_gene_per_locus([_copy(9, locus, score=500), _copy(8, locus, score=500)])
    assert [g["reference_id"] for g in kept] == [8]


def test_a_long_match_across_two_genes_does_not_take_both_loci_from_the_genes_between():
    # Dropping is against the kept gene only, never through a chain: the short
    # gene at the far end overlaps the bridging one, which is itself dropped.
    left, bridge, right = _copy(1, [[1000, 1600]], score=900), _copy(2, [[1300, 2300]], score=600), \
        _copy(3, [[2000, 2600]], score=800)
    kept, shared = one_gene_per_locus([left, bridge, right])
    assert [g["reference_id"] for g in kept] == [1, 3]
    assert [(g["reference_id"], g["locus_gene"]["reference_id"]) for g in shared] == [(2, 1)]


def test_genes_without_a_coding_model_keep_their_placements():
    rna = {"reference_id": 1, "name": "rRNA", "contig": "up1", "start": 1000, "stop": 1900, "strand": 1,
           "cds": None, "evidence": ["nucleotide"], "protein": None}
    kept, shared = one_gene_per_locus([rna, {**rna, "reference_id": 2}, _copy(3, [[1000, 1900]], score=10)])
    assert [g["reference_id"] for g in kept] == [1, 2, 3] and shared == []


def test_merge_rejects_placements_for_unknown_genes():
    with pytest.raises(ValueError, match="unknown reference gene"):
        merge_evidence([], [], {77: {"contig": "up1", "start": 1, "stop": 9, "strand": 1, "coverage": 1.0, "cds": []}}, {}, {})


# --- real miniprot ---------------------------------------------------------

def _spliced_gene(seed=3):
    """A random genome carrying one two-exon ORF; returns (genome, protein, exons)."""
    rng = random.Random(seed)
    sense = [c for c in (a + b + d for a in "TCAG" for b in "TCAG" for d in "TCAG") if translate(c) != "*"]
    exon1 = "ATG" + "".join(rng.choice(sense) for _ in range(99))
    exon2 = "".join(rng.choice(sense) for _ in range(100)) + "TAA"
    intron = "GT" + "".join(rng.choice("ACGT") for _ in range(300)) + "AG"
    left = "".join(rng.choice("ACGT") for _ in range(1000))
    right = "".join(rng.choice("ACGT") for _ in range(1000))
    genome = left + exon1 + intron + exon2 + right
    protein = translate(exon1 + exon2).rstrip("*")
    exons = [[1001, 1000 + len(exon1)], [1000 + len(exon1) + len(intron) + 1, 1000 + len(exon1) + len(intron) + len(exon2)]]
    return genome, protein, exons


@pytest.mark.skipif(not mp.have_miniprot(), reason="miniprot binary not on PATH")
@pytest.mark.parametrize("reverse", [False, True])
def test_real_miniprot_places_a_spliced_protein(tmp_path, reverse):
    genome, protein, exons = _spliced_gene()
    if reverse:
        genome = reverse_complement(genome)
    (tmp_path / "g.fa").write_text(">ctg1\n" + genome + "\n")
    (tmp_path / "p.faa").write_text(f">42\n{protein}\n>43\nMKKLLPPQQRRSSTTVVWWYY\n")

    run = mp.start_miniprot(tmp_path / "g.fa", tmp_path / "p.faa", tmp_path / "out.gff", threads=1)
    gff = run.wait(timeout=60)
    placements, ambiguous = place_proteins(mp.parse_miniprot_gff(gff))

    assert ambiguous == {} and set(placements) == {42}
    placed = placements[42]
    assert placed["identity"] == 1.0 and placed["coverage"] == 1.0
    assert placed["strand"] == (-1 if reverse else 1)
    assert placed["frameshifts"] == 0 and placed["stop_codons"] == 0
    assert len(placed["cds"]) == 2
    if not reverse:
        assert (placed["start"], placed["stop"]) == (exons[0][0], exons[1][1])
        assert placed["cds"] == exons
    assert mp.miniprot_version()
    assert run.wall_seconds is not None and run.wall_seconds >= 0


def _mitochondrial_orf(seed=5, codons=200):
    """An ORF under the invertebrate mitochondrial code (5) with a TGA every 25
    codons, which codes for tryptophan there and is a stop in the standard code."""
    rng = random.Random(seed)
    sense = [c for c in (a + b + d for a in "TCAG" for b in "TCAG" for d in "TCAG")
             if translate(c, 5) != "*" and c != "TGA"]
    return "ATG" + "".join("TGA" if i % 25 == 12 else rng.choice(sense) for i in range(codons)) + "TAA"


@pytest.mark.skipif(not mp.have_miniprot(), reason="miniprot binary not on PATH")
def test_real_miniprot_aligns_a_mitochondrial_protein_under_its_own_code(tmp_path):
    nuclear, nuclear_protein, _exons = _spliced_gene()
    rng = random.Random(9)
    orf = _mitochondrial_orf()
    flank = lambda: "".join(rng.choice("ACGT") for _ in range(1000))
    (tmp_path / "g.fa").write_text(f">ctg1\n{nuclear}\n>mito\n{flank()}{orf}{flank()}\n")
    (tmp_path / "p.faa").write_text(f">42\n{nuclear_protein}\n>7\n{translate(orf, 5).rstrip('*')}\n")
    index = {42: {"id": 42}, 7: {"id": 7, "transl_table": 5}}

    # Read with the standard code each TGA is an in-frame stop, and miniprot
    # drops this protein or reports the stops.
    run = mp.start_miniprot(tmp_path / "g.fa", tmp_path / "p.faa", tmp_path / "standard" / "out.gff", threads=1)
    standard, _ = place_proteins(mp.parse_miniprot_gff(run.wait(timeout=60)))
    assert 7 not in standard or standard[7]["stop_codons"] > 0

    sets = protein_sets(tmp_path / "p.faa", index, tmp_path)
    assert [(table, count) for table, _fasta, count in sets] == [(1, 1), (5, 1)]
    run = mp.start_miniprot(tmp_path / "g.fa", [(table, fasta) for table, fasta, _ in sets],
                            tmp_path / "out.gff", threads=1)
    gff = run.wait(timeout=60)
    placements, ambiguous = place_proteins(mp.parse_miniprot_gff(gff))

    assert ambiguous == {} and set(placements) == {42, 7}
    mito = placements[7]
    assert (mito["contig"], mito["stop_codons"], mito["frameshifts"]) == ("mito", 0, 0)
    assert mito["identity"] == 1.0 and mito["coverage"] == 1.0
    assert placements[42] == standard[42], "the standard-code protein is placed as before"
    text = gff.read_text()
    assert text.count("##gff-version") == 1 and "ID=MPT5_000001" in text
    assert list(tmp_path.glob("out.gff.*.part")) == []


def test_protein_sets_split_proteins_by_their_genes_genetic_code(tmp_path):
    fasta = tmp_path / "p.faa"
    fasta.write_text(">1\nMAAA\n>2\nMCCC\n>3\nMDDD\n>4\nMEEE\nKKK\n>5 a description\nMFFF\n")
    # 11, the plastid code, translates every codon as the standard code does.
    index = {1: {"transl_table": None}, 2: {"transl_table": 11}, 3: {"transl_table": 5}, 4: {}, 5: {"transl_table": 5}}

    sets = protein_sets(fasta, index, tmp_path)

    assert [(table, count) for table, _fasta, count in sets] == [(1, 3), (5, 2)]
    assert sets[0][1].read_text() == ">1\nMAAA\n>2\nMCCC\n>4\nMEEE\nKKK\n"
    assert sets[1][1].read_text() == ">3\nMDDD\n>5 a description\nMFFF\n"


def test_protein_sets_keep_the_fasta_as_it_is_under_one_code(tmp_path):
    fasta = tmp_path / "p.faa"
    fasta.write_text(">1\nMAAA\n>2\nMCCC\n")

    assert protein_sets(fasta, {1: {}, 2: {"transl_table": 11}}, tmp_path) == [(1, fasta, 2)]
    assert protein_sets(fasta, {1: {"transl_table": 12}, 2: {"transl_table": 12}}, tmp_path) == [(12, fasta, 2)]
    assert list(tmp_path.glob("reference_proteins.T*")) == []


def _fake_miniprot(tmp_path, monkeypatch, body):
    """A miniprot on PATH that runs ``body`` (shell) instead of aligning."""
    binary = tmp_path / "bin" / "miniprot"
    binary.parent.mkdir()
    binary.write_text(f"#!/bin/sh\n{body}\n")
    binary.chmod(0o755)
    monkeypatch.setenv("PATH", f"{binary.parent}:{os.environ['PATH']}")
    for name in ("g.fa", "p.faa"):
        (tmp_path / name).write_text(">x\nACGT\n")
    return tmp_path / "g.fa", tmp_path / "p.faa", tmp_path / "out" / "proteins.gff"


def test_a_failed_miniprot_run_raises_with_the_end_of_its_messages(tmp_path, monkeypatch):
    genome, proteins, gff = _fake_miniprot(tmp_path, monkeypatch,
                                           "echo '[M::main] started' >&2; echo '[ERROR] out of memory' >&2; exit 3")
    run = mp.start_miniprot(genome, proteins, gff)
    with pytest.raises(RuntimeError, match=r"(?s)miniprot failed \(rc=3\): .*out of memory"):
        run.wait()
    assert run.wall_seconds is not None


def test_a_miniprot_run_can_be_stopped_or_waited_on_with_a_limit(tmp_path, monkeypatch):
    genome, proteins, gff = _fake_miniprot(tmp_path, monkeypatch, "echo '##gff-version 3'; exec sleep 30")
    run = mp.start_miniprot(genome, proteins, gff)
    with pytest.raises(subprocess.TimeoutExpired):
        run.wait(timeout=0.2)
    assert run.process.poll() is not None, "an overrun stops the run"

    run = mp.start_miniprot(genome, proteins, gff)
    run.stop()
    assert run.process.poll() is not None and run.wall_seconds < 30


# Prints a GFF3 naming the -T and -P it was given.
_ECHO_CODE = ('while [ $# -gt 0 ]; do case "$1" in -T) t=$2;; -P) p=$2;; esac; shift; done\n'
              'printf "##gff-version 3\\nctg\\tminiprot\\tmRNA\\t1\\t9\\t0\\t+\\t.\\tID=%s000001;T=%s\\n" "$p" "$t"')


def test_miniprot_runs_each_genetic_code_in_turn_into_one_gff(tmp_path, monkeypatch):
    genome, proteins, gff = _fake_miniprot(tmp_path, monkeypatch, _ECHO_CODE)
    mitochondrial = tmp_path / "m.faa"
    mitochondrial.write_text(">7\nMW\n")

    run = mp.start_miniprot(genome, [(1, proteins), (5, mitochondrial)], gff, threads=2)

    assert run.wait(timeout=10) == gff
    assert gff.read_text() == ("##gff-version 3\nctg\tminiprot\tmRNA\t1\t9\t0\t+\t.\tID=MP000001;T=1\n"
                               "ctg\tminiprot\tmRNA\t1\t9\t0\t+\t.\tID=MPT5_000001;T=5\n")
    assert list(gff.parent.glob("*.part")) == []
    log = gff.with_name("proteins.gff.log").read_text()
    assert f"# miniprot -t 2 -T 1 -P MP --gff {genome} {proteins}" in log and "-T 5 -P MPT5_" in log


def test_a_failed_later_run_fails_the_protein_track(tmp_path, monkeypatch):
    genome, proteins, gff = _fake_miniprot(
        tmp_path, monkeypatch, 'case "$*" in *"-T 5"*) echo "[ERROR] bad code" >&2; exit 2;; esac\n' + _ECHO_CODE)

    run = mp.start_miniprot(genome, [(1, proteins), (5, proteins)], gff)

    with pytest.raises(RuntimeError, match=r"(?s)rc=2.*bad code"):
        run.wait(timeout=10)


def test_stopping_miniprot_starts_no_later_run(tmp_path, monkeypatch):
    marker = tmp_path / "second-run"
    genome, proteins, gff = _fake_miniprot(
        tmp_path, monkeypatch, f'case "$*" in *"-T 5"*) touch {marker}; exit 0;; esac\nexec sleep 30')

    run = mp.start_miniprot(genome, [(1, proteins), (5, proteins)], gff)
    run.stop()

    assert run.process.poll() is not None and run.wall_seconds < 30
    assert not marker.exists()
    with pytest.raises(RuntimeError):
        run.wait()


@pytest.mark.parametrize("strand,segments", [(-1, [[100, 180]]), (1, [[120, 170]]), (1, [[181, 200]])])
def test_track_agreement_requires_strand_and_cds_overlap(strand, segments):
    from services.submission_proteins import track_agreement
    gene = {"contig": "q", "start": 1, "stop": 500, "strand": 1,
            "cds": {"segments": [[100, 180]]}}
    protein = {"contig": "q", "start": 1, "stop": 500, "strand": strand, "cds": segments}
    assert track_agreement(gene, protein)["agrees"] is False
