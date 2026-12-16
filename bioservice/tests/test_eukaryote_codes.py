"""Genetic codes for other-eukaryote bundles (C6).

SnpEff's Yeast_Mitochondrial differs from NCBI code 3 in one start codon (GTG),
so the exact-match rule refused every fungus with a mitochondrion. Where no
installed table matches, NCBI's own definition goes into the bundle.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest
from Bio.Data import CodonTable

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import settings  # noqa: E402
from variants.eukaryote_import import ALL_CODONS, code_names, ncbi_table_definition  # noqa: E402


def snpeff_config(tmp_path, monkeypatch):
    standard = ncbi_table_definition(CodonTable.unambiguous_dna_by_id[1])
    yeast_mito = ncbi_table_definition(CodonTable.unambiguous_dna_by_id[3]).replace("GTG/V+", "GTG/V")
    path = tmp_path / "snpEff.config"
    path.write_text(f"codon.Standard : {standard}\ncodon.Yeast_Mitochondrial : {yeast_mito}\n")
    monkeypatch.setattr(settings, "snpeff_config", str(path))


def test_an_exact_installed_table_is_used_by_name(tmp_path, monkeypatch):
    snpeff_config(tmp_path, monkeypatch)
    custom = {}

    assert code_names({1}, custom) == {1: "Standard"}
    assert custom == {}


def test_a_code_with_no_exact_table_gets_ncbis_own_definition(tmp_path, monkeypatch):
    snpeff_config(tmp_path, monkeypatch)
    custom = {}

    names = code_names({1, 3}, custom)

    assert names == {1: "Standard", 3: "NCBI_3"}
    definition = custom["NCBI_3"]
    assert "GTG/V+" in definition and "TGA/W" in definition and "ATA/M+" in definition
    assert len(definition.split(", ")) == len(ALL_CODONS) == 64


def test_without_a_place_for_custom_tables_it_still_refuses(tmp_path, monkeypatch):
    snpeff_config(tmp_path, monkeypatch)

    with pytest.raises(ValueError, match="No exact SnpEff translation table for NCBI genetic code 3"):
        code_names({3})


def test_context_dependent_stops_still_need_review(tmp_path, monkeypatch):
    snpeff_config(tmp_path, monkeypatch)

    with pytest.raises(ValueError, match="manually reviewed SPEC"):
        code_names({27}, {})
