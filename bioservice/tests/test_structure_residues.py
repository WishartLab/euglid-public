"""Placing a variant's residue on a structure, and every way that must refuse."""
from __future__ import annotations

import random

import pytest

from services import structure_residues as sr
from tests.structure_helpers import write_cif

AA = "ACDEFGHIKLMNPQRSTVWY"


def protein(n, seed):
    return "".join(random.Random(seed).choices(AA, k=n))


BEFORE, EXON, AFTER = protein(120, 1), protein(30, 2), protein(150, 3)
ISOFORM_WITH_EXON = BEFORE + EXON + AFTER     # our stored protein, 300 aa
CANONICAL = BEFORE + AFTER                    # UniProt canonical, 270 aa


def test_one_letter_reads_both_spellings():
    assert sr.one_letter("Thr") == sr.one_letter("THR") == sr.one_letter("T") == "T"
    assert sr.one_letter("Ter") is None
    assert sr.one_letter(None) is None
    assert sr.one_letter("") is None


def test_identical_sequences_match_directly():
    check = sr.check_residue(CANONICAL + "*", CANONICAL, 200, ref_aa=sr.one_letter(CANONICAL[199]))
    assert check.status == "match" and check.position == 200 and check.placed


def test_an_isoform_residue_is_mapped_past_the_extra_exon():
    # Residue 200 of ours is residue 170 of the canonical sequence.
    check = sr.check_residue(ISOFORM_WITH_EXON, CANONICAL, 200)
    assert check.status == "mapped"
    assert check.position == 170
    assert type(check.position) is int  # not numpy's, which JSON cannot encode
    assert CANONICAL[169] == ISOFORM_WITH_EXON[199]


def test_a_residue_in_the_extra_exon_has_no_counterpart():
    check = sr.check_residue(ISOFORM_WITH_EXON, CANONICAL, 135)
    assert check.status == "mismatch" and not check.placed
    assert "no counterpart" in check.reason


def test_a_residue_beside_the_exon_junction_fails_the_window():
    # Mapped and the same amino acid, but its neighbours on one side are the
    # exon the other sequence lacks: not the same context, so not placed.
    check = sr.check_residue(ISOFORM_WITH_EXON, CANONICAL, 155)
    assert check.status == "mismatch"
    assert "either side" in check.reason


def test_the_variant_reference_must_be_our_residue():
    wrong = next(a for a in AA if a != CANONICAL[49])
    check = sr.check_residue(CANONICAL, CANONICAL, 50, ref_aa=wrong)
    assert check.status == "mismatch"
    assert "the variant says" in check.reason


def test_the_structure_must_have_the_same_amino_acid():
    changed = CANONICAL[:99] + next(a for a in AA if a != CANONICAL[99]) + CANONICAL[100:]
    check = sr.check_residue(CANONICAL, changed, 100)
    assert check.status == "mismatch"
    assert "where our protein has" in check.reason


def test_a_residue_beyond_our_protein_is_refused():
    check = sr.check_residue(CANONICAL, CANONICAL, 999)
    assert check.status == "mismatch" and "beyond" in check.reason


def test_a_construct_missing_the_start_maps_with_an_offset():
    construct = CANONICAL[40:]
    check = sr.check_residue(CANONICAL, construct, 100)
    assert check.status == "mapped" and check.position == 60


# --- reading structure files ---------------------------------------------------

def test_read_chain_keeps_what_was_observed(tmp_path):
    atoms = [
        ("ATOM", "A", 1, "MET", "N", ".", 1, (0, 0, 0), 50, "P12345-1", 10),
        ("ATOM", "A", 1, "MET", "CA", ".", 1, (1, 0, 0), 50, "P12345-1", 10),
        ("ATOM", "A", 2, "THR", "CA", "A", 1, (4, 0, 0), 60, "P12345-1", 11),
        ("ATOM", "A", 2, "THR", "CA", "B", 1, (4, 9, 0), 60, "P12345-1", 11),   # second altloc
        ("ATOM", "A", 3, "GLY", "N", ".", 1, (7, 0, 0), 70, "P12345-1", 12),    # no CA
        ("HETATM", "A", 4, "HOH", "O", ".", 1, (9, 0, 0), 10, None, None),
        ("ATOM", "B", 1, "LYS", "CA", ".", 1, (0, 5, 0), 50, "P12345-1", 10),   # other chain
        ("ATOM", "A", 1, "MET", "CA", ".", 2, (1, 1, 1), 50, "P12345-1", 10),   # second model
    ]
    residues = sr.read_chain(write_cif(tmp_path / "e.cif", atoms), "A")

    assert [(r.label_seq_id, r.aa, r.unp_num) for r in residues] == [(1, "M", 10), (2, "T", 11)]
    assert residues[1].ca == (4.0, 0.0, 0.0)
    assert residues[0].auth_seq_id == "101"


def test_residues_are_keyed_by_uniprot_number_or_model_position(tmp_path):
    atoms = [("ATOM", "A", i, "ALA", "CA", ".", 1, (i * 3.8, 0, 0), 90, "P12345-1", i + 40)
             for i in range(1, 6)]
    residues = sr.read_chain(write_cif(tmp_path / "e.cif", atoms), "A")

    assert sorted(sr.by_uniprot_number(residues, "P12345")) == [41, 42, 43, 44, 45]
    assert sr.by_uniprot_number(residues, "Q99999") == {}
    assert sorted(sr.by_sequence_position(residues)) == [1, 2, 3, 4, 5]


def test_an_alphafold_model_has_no_sifts_columns(tmp_path):
    atoms = [("ATOM", "A", i, "ALA", "CA", ".", 1, (i * 3.8, 0, 0), 85.5, None, None) for i in (1, 2)]
    residues = sr.read_chain(write_cif(tmp_path / "m.cif", atoms, sifts=False), "A")
    assert [(r.unp_accession, r.b_factor) for r in residues] == [(None, 85.5), (None, 85.5)]


def test_nearby_engineered_mutations_are_found(tmp_path):
    sequence = "AAAAAAAAAA"
    atoms = [("ATOM", "A", i, "ALA", "CA", ".", 1, (i * 3.8, 0, 0), 90, "P12345", i) for i in range(1, 11)]
    atoms[5] = ("ATOM", "A", 6, "CYS", "CA", ".", 1, (6 * 3.8, 0, 0), 90, "P12345", 6)    # 7.6 Å from 4
    atoms[8] = ("ATOM", "A", 9, "CYS", "CA", ".", 1, (9 * 3.8, 0, 0), 90, "P12345", 9)    # 19 Å from 4
    by_number = sr.by_uniprot_number(sr.read_chain(write_cif(tmp_path / "e.cif", atoms), "A"), "P12345")

    assert sr.nearby_differences(by_number, sequence, center=4) == [6]
    assert sr.nearby_differences(by_number, sequence, center=99) == []


@pytest.mark.parametrize("seq", ["MKV*", "mkv", " MKV "])
def test_clean_sequence(seq):
    assert sr.clean_sequence(seq) == "MKV"


def test_sequence_agreement_of_the_same_protein():
    assert sr.sequence_agreement(SEQ, SEQ + "*") == sr.Agreement(1.0, 1.0)
    assert sr.sequence_agreement(SEQ, SEQ).same_protein


def test_a_few_substitutions_still_agree():
    changed = "".join("W" if i in (10, 50, 90) and a != "W" else a for i, a in enumerate(SEQ))
    agreement = sr.sequence_agreement(SEQ, changed)
    assert agreement.coverage == 1.0 and agreement.identity < 1.0
    assert agreement.same_protein


def test_a_sequence_missing_much_of_ours_does_not_agree():
    agreement = sr.sequence_agreement(SEQ, SEQ[: len(SEQ) // 2])
    assert agreement.identity == 1.0 and agreement.coverage == pytest.approx(0.5, abs=0.01)
    assert not agreement.same_protein


def test_nothing_to_compare_does_not_agree():
    assert sr.sequence_agreement(SEQ, "") == sr.Agreement(0.0, 0.0)


def test_every_engineered_difference_in_a_chain_is_counted(tmp_path):
    from tests.structure_helpers import chain_atoms
    path = write_cif(tmp_path / "x.cif", chain_atoms(SEQ, "A", unp_acc="P12345", replace={5: "W", 70: "W"}))
    residues = sr.by_uniprot_number(sr.read_chain(path, "A"), "P12345")
    expected = [p for p in (5, 70) if SEQ[p - 1] != "W"]
    assert sr.differences(residues, SEQ) == expected


SEQ = CANONICAL   # a protein for the whole-sequence tests above
