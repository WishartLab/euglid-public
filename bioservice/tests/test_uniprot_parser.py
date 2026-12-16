"""parse_uniprot_entry against real UniProt REST JSON.

Fixtures are `GET https://rest.uniprot.org/uniprotkb/<acc>.json` for EGFR
(P00533) and BRCA1 (P38398), fetched 2026-09-29 and trimmed to the comments,
features and cross-references the parser reads (plus a few it must ignore). The
REST JSON spells types as words ("CATALYTIC ACTIVITY", "Active site"); until
this was fixed the parser compared against flat-file keys, and production held
no domain, site, transmembrane, signal-peptide, catalytic-activity,
subcellular-location or tissue value for any gene.
"""
import json
from pathlib import Path

import pytest

from tools.UniProtService import parse_uniprot_entry

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def egfr():
    return parse_uniprot_entry(json.loads((FIXTURES / "uniprot_P00533_egfr.json").read_text()))


@pytest.fixture
def brca1():
    return parse_uniprot_entry(json.loads((FIXTURES / "uniprot_P38398_brca1.json").read_text()))


def test_domain_features_keep_their_type_and_positions(egfr, brca1):
    assert egfr["domains"] == [
        {"name": "Repeat (approximate)", "type": "Repeat", "start": 75, "end": 300},
        {"name": "Repeat (approximate)", "type": "Repeat", "start": 390, "end": 600},
        {"name": "Protein kinase", "type": "Domain", "start": 712, "end": 979},
    ]
    # BRCA1's RING finger is a "Zinc finger" feature, not a "Domain" one.
    assert brca1["domains"] == [
        {"name": "BRCT 1", "type": "Domain", "start": 1642, "end": 1736},
        {"name": "BRCT 2", "type": "Domain", "start": 1756, "end": 1855},
        {"name": "RING-type", "type": "Zinc finger", "start": 24, "end": 65},
    ]


def test_topological_domains_and_chains_are_not_domains(egfr):
    names = {d["name"] for d in egfr["domains"]}
    assert "Extracellular" not in names
    assert "Epidermal growth factor receptor" not in names


def test_sites_transmembrane_and_signal_peptide(egfr):
    assert egfr["active_sites"] == [{"description": "Proton acceptor", "position": 837}]
    # The ligand is named in `ligand`; the feature description is empty.
    assert egfr["binding_sites"] == [
        {"description": "ATP", "ligand_id": "CHEBI:30616", "start": 718, "end": 726},
        {"description": "ATP", "ligand_id": "CHEBI:30616", "start": 745, "end": 745},
        {"description": "ATP", "ligand_id": "CHEBI:30616", "start": 790, "end": 791},
    ]
    assert egfr["transmembrane_regions"] == [{"start": 646, "end": 668}]
    assert egfr["signal_peptide"] == {"start": 1, "end": 24}


def test_catalytic_activity_takes_the_rhea_reaction_not_its_compounds(egfr):
    assert egfr["catalytic_activity"] == [{
        "reaction": "L-tyrosyl-[protein] + ATP = O-phospho-L-tyrosyl-[protein] + ADP + H(+)",
        "ec": "2.7.10.1",
        "rhea_id": "RHEA:10596",
        "chebi_ids": ["CHEBI:15378", "CHEBI:30616", "CHEBI:46858", "CHEBI:61978", "CHEBI:456216"],
    }]


def test_catalytic_activity_without_cross_references(brca1):
    [reaction] = brca1["catalytic_activity"]
    assert reaction["ec"] == "2.3.2.27"
    assert reaction["rhea_id"] is None
    assert reaction["chebi_ids"] == []


def test_subcellular_location_and_tissue(egfr, brca1):
    assert egfr["subcellular_location"] == [
        "Cell membrane", "Endoplasmic reticulum membrane", "Golgi apparatus membrane",
        "Nucleus membrane", "Endosome", "Endosome membrane", "Nucleus",
        "Secreted (Isoform 2)",
    ]
    # An isoform-scoped location stays distinct from the same place unscoped.
    assert brca1["subcellular_location"] == ["Nucleus", "Chromosome", "Cytoplasm", "Cytoplasm (Isoform 3)"]
    assert egfr["tissue_specificity"] == "Ubiquitously expressed. Isoform 2 is also expressed in ovarian cancers"


def test_go_terms_carry_evidence_code_and_assigner(egfr):
    assert egfr["go_biological_process"] == [
        {"id": "GO:0007166", "term": "cell surface receptor signaling pathway", "evidence_code": "IDA", "assigned_by": "MGI"},
        {"id": "GO:0098609", "term": "cell-cell adhesion", "evidence_code": "IMP", "assigned_by": "UniProtKB"},
    ]
    assert egfr["go_molecular_function"] == [
        {"id": "GO:0051015", "term": "actin filament binding", "evidence_code": "IDA", "assigned_by": "UniProtKB"},
        {"id": "GO:0005524", "term": "ATP binding", "evidence_code": "IEA", "assigned_by": "InterPro"},
    ]
    assert [t["evidence_code"] for t in egfr["go_cellular_component"]] == ["IBA", "IDA", "IEA"]


def test_pfam_and_interpro_keep_names_beside_the_id_lists(egfr, brca1):
    assert egfr["pfam_ids"] == ["PF00757", "PF14843", "PF07714", "PF01030", "PF21314"]
    assert egfr["pfam"][2] == {"id": "PF07714", "name": "PK_Tyr_Ser-Thr"}
    assert brca1["pfam"] == [
        {"id": "PF00533", "name": "BRCT"},
        {"id": "PF12820", "name": "BRCT_assoc"},
        {"id": "PF00097", "name": "zf-C3HC4"},
    ]
    assert egfr["interpro"][0] == {"id": "IPR006211", "name": "Furin-like_Cys-rich_dom"}
    assert egfr["interpro_ids"] == [entry["id"] for entry in egfr["interpro"]]


def test_refseq_proteins_map_to_uniprot_isoforms(egfr):
    assert egfr["reviewed"] is True
    assert egfr["canonical_isoform"] == "P00533-1"
    assert egfr["refseq_isoforms"] == {
        "NP_005219.2": "P00533-1",
        "NP_958439.1": "P00533-4",
        "NP_958440.1": "P00533-2",
        "NP_958441.1": "P00533-3",
    }
    assert egfr["gene_ids"] == ["1956"]


def test_brca1_protein_the_build_stores_is_not_cross_referenced(brca1):
    # The build keeps the first transcript of NCBI's product report,
    # NM_001407571.1 / NP_001394500.1. UniProt lists 33 BRCA1 RefSeq proteins,
    # not that one, so an exact RefSeq join misses BRCA1; its GeneID does not.
    assert brca1["canonical_isoform"] == "P38398-1"
    assert brca1["refseq_isoforms"]["NP_009225.1"] == "P38398-1"
    assert len(brca1["refseq_ids"]) == 33
    assert "NP_001394500.1" not in brca1["refseq_ids"]
    assert brca1["gene_ids"] == ["672"]


def test_single_sequence_entry_and_flat_file_spellings():
    entry = {
        "entryType": "UniProtKB unreviewed (TrEMBL)",
        "primaryAccession": "A0A0B4J2F0",
        "features": [
            {"type": "DOMAIN", "description": "SH3", "location": {"start": {"value": 12}, "end": {"value": 68}}},
            {"type": "ACT_SITE", "description": "Nucleophile", "location": {"start": {"value": 30}, "end": {"value": 30}}},
            {"type": "TRANSMEM", "location": {"start": {"value": 100}, "end": {"value": 120}}},
            {"type": "Domain", "description": "Unknown end", "location": {"start": {"value": 200}, "end": {"modifier": "UNKNOWN"}}},
        ],
        "comments": [{"commentType": "TISSUE_SPECIFICITY", "texts": [{"value": "Brain"}]}],
        "uniProtKBCrossReferences": [
            {"database": "RefSeq", "id": "XP_000000001.1", "properties": []},
        ],
    }
    parsed = parse_uniprot_entry(entry)
    assert parsed["reviewed"] is False
    assert parsed["domains"] == [
        {"name": "SH3", "type": "DOMAIN", "start": 12, "end": 68},
        {"name": "Unknown end", "type": "Domain", "start": 200, "end": None},
    ]
    assert parsed["active_sites"] == [{"description": "Nucleophile", "position": 30}]
    assert parsed["transmembrane_regions"] == [{"start": 100, "end": 120}]
    assert parsed["tissue_specificity"] == "Brain"
    # No alternative products: the one RefSeq protein is the canonical sequence.
    assert parsed["canonical_isoform"] == "A0A0B4J2F0"
    assert parsed["refseq_isoforms"] == {"XP_000000001.1": "A0A0B4J2F0"}
