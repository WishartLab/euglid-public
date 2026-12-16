"""Tier selection end to end: lookup, download, parse, place, superpose, with
fake sources and the real cache in a temporary directory."""
from __future__ import annotations

import hashlib
import random
from functools import partial
from types import SimpleNamespace

import pytest

from services import structure_cache
from services.structure_resolve import resolve
from tests.structure_helpers import chain_atoms, cif_text
from tools.structure_sources import StructureSourceError

AA = "ACDEFGHIKLMNPQRSTVWY"
ACC = "P12345"
OURS = "".join(random.Random(11).choices(AA, k=120))
POS = 60
REF = OURS[POS - 1]


def md5(sequence):
    return hashlib.md5(sequence.encode()).hexdigest()


def pdb_entry(pdb_id, *, chain="B", resolution=2.0, method="X-ray diffraction", observed=(10, 70)):
    return {"accession": pdb_id, "bestChainId": chain,
            "additionalData": {"experiment": method, "resolution": resolution,
                               "residueCount": observed[1] - observed[0] + 1, "title": f"{pdb_id} title"},
            "residues": [{"startIndex": observed[0], "endIndex": observed[1], "indexType": "UNIPROT",
                          "observed": "Y"}]}


def pdb_file(*, chain="B", first=10, last=70, replace=None):
    # A construct numbered from its own first residue, with SIFTS UniProt numbers.
    return cif_text(chain_atoms(OURS, chain, first=first, last=last, plddt=30.0, unp_acc=f"{ACC}-1",
                                label_offset=1 - first, replace=replace))


def afdb_model(model_id="AF-P12345-F1", sequence=OURS, version=6):
    return {"modelEntityId": model_id, "latestVersion": version, "sequence": sequence,
            "sequenceChecksum": md5(sequence), "sequenceStart": 1, "globalMetricValue": 85.0,
            "toolUsed": "AlphaFold Monomer v2.0 pipeline",
            "cifUrl": f"https://afdb.test/{model_id}.cif", "paeDocUrl": f"https://afdb.test/{model_id}-pae.json"}


def afdb_file(sequence=OURS, plddt=90.0):
    return cif_text(chain_atoms(sequence, "A", plddt=plddt), sifts=False)


class Sources:
    PDBE_ENTRY_CIF = "https://pdbe.test/{pdb_id}.cif.gz"

    def __init__(self, *, pdbe=None, afdb=None, files=None, down=()):
        self.pdbe, self.afdb, self.files, self.down = pdbe or {}, afdb or {}, files or {}, set(down)
        self.calls = []

    def pdbe_entries(self, accession):
        self.calls.append(("pdbe", accession))
        if "pdb" in self.down:
            raise StructureSourceError("PDBe unreachable")
        return self.pdbe.get(accession)

    def alphafold_models(self, accession):
        self.calls.append(("afdb", accession))
        if "afdb" in self.down:
            raise StructureSourceError("AlphaFold DB unreachable")
        return self.afdb.get(accession, [])

    def download(self, url, dest, gunzip=False):
        self.calls.append(("download", url))
        if url not in self.files:
            raise StructureSourceError(f"download of {url} failed: HTTP 404")
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(self.files[url])
        return dest.stat().st_size


def run(tmp_path, sources, **kwargs):
    cache = SimpleNamespace(
        cached_lookup=partial(structure_cache.cached_lookup, root=tmp_path),
        cached_file=partial(structure_cache.cached_file, root=tmp_path, download=sources.download),
        REFRESH_DAYS=30,
    )
    options = {"uniprot_accession": ACC, "sequence": OURS + "*", "position": POS, "ref_aa": REF, **kwargs}
    return resolve(**options, sources=sources, cache=cache)


def both_tiers(**pdbe_options):
    return Sources(
        pdbe={ACC: {"sequence": OURS, "length": len(OURS), "data": [pdb_entry("1abc", **pdbe_options)]}},
        afdb={ACC: [afdb_model()]},
        files={"https://pdbe.test/1abc.cif.gz": pdb_file(),
               "https://afdb.test/AF-P12345-F1.cif": afdb_file(),
               "https://afdb.test/AF-P12345-F1-pae.json": '{"predicted_aligned_error": [[0]]}'},
    )


def test_both_tiers_place_the_residue_and_are_superposed(tmp_path):
    answer = run(tmp_path, both_tiers())

    experimental, predicted = answer["structures"]
    assert (experimental["tier"], experimental["id"], experimental["chain"]) == ("experimental", "1ABC", "B")
    assert experimental["residue"] == {"check": "match", "uniprot_position": 60, "chain": "B",
                                       "label_seq_id": 51, "auth_seq_id": "151", "ins_code": "",
                                       "amino_acid": REF}
    assert experimental["file"] == "pdb/1abc/entry.cif"
    assert experimental["licence"].startswith("CC0")

    assert (predicted["tier"], predicted["id"], predicted["version"]) == ("predicted", "AF-P12345-F1", "6")
    assert predicted["exact_sequence"] is True
    assert predicted["residue"]["plddt"] == 90.0 and predicted["residue"]["interpretable"] is True
    assert predicted["file"] == "afdb/AF-P12345-F1-v6/model.cif"
    assert predicted["pae_file"] == "afdb/AF-P12345-F1-v6/pae.json"

    superposition = answer["superposition"]
    assert (superposition["fixed"], superposition["moving"]) == ("1ABC", "AF-P12345-F1")
    assert superposition["pairs_shared"] == 61
    assert superposition["rmsd_local"] < 1e-3
    assert len(superposition["matrix"]) == 16
    assert answer["unavailable"] == [] and answer["sequence_md5"] == md5(OURS)


def test_an_entry_that_did_not_observe_the_residue_is_not_used(tmp_path):
    sources = both_tiers(observed=(70, 110))
    answer = run(tmp_path, sources)

    assert [s["tier"] for s in answer["structures"]] == ["predicted"]
    assert "none resolves residue 60" in answer["notes"][0]
    assert ("download", "https://pdbe.test/1abc.cif.gz") not in sources.calls


def test_an_engineered_mutation_beside_the_residue_rules_an_entry_out(tmp_path):
    other = next(a for a in AA if a != OURS[61])
    sources = both_tiers()
    sources.pdbe[ACC]["data"] = [pdb_entry("1abc", resolution=1.5), pdb_entry("2def", resolution=2.5)]
    sources.files["https://pdbe.test/1abc.cif.gz"] = pdb_file(replace={62: other})
    sources.files["https://pdbe.test/2def.cif.gz"] = pdb_file()

    answer = run(tmp_path, sources)

    assert answer["structures"][0]["id"] == "2DEF"
    assert any("1abc" in n and "within 8 Å" in n for n in answer["notes"])


def test_better_resolution_ranks_first(tmp_path):
    sources = both_tiers()
    sources.pdbe[ACC]["data"] = [pdb_entry("2def", resolution=3.2), pdb_entry("1abc", resolution=1.9),
                                 pdb_entry("3ghi", method="Electron Microscopy", resolution=4.5)]
    sources.files["https://pdbe.test/2def.cif.gz"] = pdb_file()

    assert run(tmp_path, sources)["structures"][0]["id"] == "1ABC"


def test_the_isoform_model_is_looked_up_first(tmp_path):
    isoform = OURS[:30] + OURS[40:]   # our stored protein lacks residues 31-40 of the entry
    sources = Sources(afdb={f"{ACC}-2": [afdb_model("AF-P12345-2-F1", sequence=isoform)],
                            ACC: [afdb_model()]},
                      files={"https://afdb.test/AF-P12345-2-F1.cif": afdb_file(isoform)})

    answer = run(tmp_path, sources, sequence=isoform, uniprot_isoform=f"{ACC}-2", position=50,
                 ref_aa=isoform[49])

    (model,) = answer["structures"]
    assert model["id"] == "AF-P12345-2-F1" and model["exact_sequence"] is True
    assert ("afdb", ACC) not in sources.calls      # the exact model was found under the isoform


def test_a_model_of_another_isoform_is_used_only_where_the_residue_maps(tmp_path):
    with_exon = OURS[:30] + "W" * 12 + OURS[30:]   # our protein has an exon the entry lacks
    sources = Sources(afdb={ACC: [afdb_model()]}, files={"https://afdb.test/AF-P12345-F1.cif": afdb_file()})

    mapped = run(tmp_path, sources, sequence=with_exon, position=POS + 12, ref_aa=REF)
    (model,) = mapped["structures"]
    assert model["exact_sequence"] is False
    assert model["residue"]["check"] == "mapped" and model["residue"]["uniprot_position"] == POS

    in_exon = run(tmp_path, sources, sequence=with_exon, position=35, ref_aa="W")
    assert in_exon["structures"] == []
    assert "none of exactly this protein" in in_exon["notes"][-1]


def test_a_low_confidence_residue_is_marked_not_interpretable(tmp_path):
    sources = Sources(afdb={ACC: [afdb_model()]},
                      files={"https://afdb.test/AF-P12345-F1.cif": afdb_file(plddt=lambda p: 40.0 if p == POS else 90.0)})

    (model,) = run(tmp_path, sources)["structures"]
    assert model["residue"]["plddt"] == 40.0 and model["residue"]["interpretable"] is False


def test_a_missing_pae_file_is_a_note_not_a_failure(tmp_path):
    sources = Sources(afdb={ACC: [afdb_model()]}, files={"https://afdb.test/AF-P12345-F1.cif": afdb_file()})

    answer = run(tmp_path, sources)

    assert answer["structures"][0]["pae_file"] is None
    assert any("predicted aligned error" in n for n in answer["notes"])


def test_one_unreachable_source_is_reported_beside_the_other(tmp_path):
    sources = both_tiers()
    sources.down = {"pdb"}

    answer = run(tmp_path, sources)

    assert [s["tier"] for s in answer["structures"]] == ["predicted"]
    assert answer["unavailable"] == [{"source": "pdb", "error": "PDBe unreachable"}]


def test_both_sources_unreachable_is_an_error_not_an_empty_answer(tmp_path):
    sources = both_tiers()
    sources.down = {"pdb", "afdb"}

    with pytest.raises(StructureSourceError, match="PDBe unreachable; AlphaFold DB unreachable"):
        run(tmp_path, sources)


def test_a_variant_that_disagrees_with_our_protein_is_refused(tmp_path):
    wrong = next(a for a in AA if a != REF)
    with pytest.raises(ValueError, match="variant and the stored protein disagree"):
        run(tmp_path, both_tiers(), ref_aa=wrong)


def test_answers_and_files_are_reused(tmp_path):
    sources = both_tiers()
    run(tmp_path, sources)
    first = len(sources.calls)

    run(tmp_path, sources)

    assert len(sources.calls) == first   # nothing asked or downloaded twice


# --- the whole protein (a gene card: no residue) ------------------------------

def whole(tmp_path, sources, **kwargs):
    return run(tmp_path, sources, position=None, ref_aa=None, **kwargs)


def test_a_whole_protein_answer_shows_both_tiers_superposed_over_the_chain(tmp_path):
    answer = whole(tmp_path, both_tiers())

    assert answer["position"] is None
    experimental, predicted = answer["structures"]
    assert (experimental["id"], experimental["chain"], experimental["residue"]) == ("1ABC", "B", None)
    assert experimental["coverage"] == {"first": 10, "last": 70, "observed": 61, "fraction": round(61 / 120, 4)}
    assert experimental["agreement"] == {"identity": 1.0, "coverage": 1.0}
    assert experimental["engineered"] == 0
    assert (predicted["residue"], predicted["exact_sequence"]) == (None, True)
    assert predicted["pae_file"] == "afdb/AF-P12345-F1-v6/pae.json"

    superposition = answer["superposition"]
    assert superposition["fit_scope"] == "whole chain" and superposition["rmsd_local"] is None
    assert superposition["pairs_shared"] == 61
    assert [c["id"] for c in answer["pdb_candidates"]] == ["1ABC"]


def test_a_whole_protein_answer_prefers_the_entry_that_shows_most_of_it(tmp_path):
    sources = both_tiers()
    sources.pdbe[ACC]["data"] = [
        pdb_entry("1abc", resolution=1.5, observed=(10, 40)),                         # sharp, small
        pdb_entry("2def", resolution=2.5, observed=(5, 110)),                         # good, most of it
        pdb_entry("3ghi", method="Electron Microscopy", resolution=4.5, observed=(1, 120)),  # all, blurred
    ]
    sources.files["https://pdbe.test/2def.cif.gz"] = pdb_file(first=5, last=110)

    answer = whole(tmp_path, sources)

    assert answer["structures"][0]["id"] == "2DEF"
    assert [c["id"] for c in answer["pdb_candidates"]] == ["2DEF", "1ABC", "3GHI"]
    assert answer["pdb_candidates"][0] == {
        "id": "2DEF", "chain": "B", "method": "X-ray diffraction", "resolution": 2.5, "title": "2def title",
        "first": 5, "last": 110, "observed": 106, "fraction": round(106 / 120, 4)}
    assert ("download", "https://pdbe.test/1abc.cif.gz") not in sources.calls   # ranked without downloading


def test_a_whole_protein_answer_counts_engineered_residues_rather_than_refusing(tmp_path):
    other = next(a for a in AA if a != OURS[61])
    sources = both_tiers()
    sources.files["https://pdbe.test/1abc.cif.gz"] = pdb_file(replace={62: other})

    (experimental, _predicted) = whole(tmp_path, sources)["structures"]

    assert experimental["id"] == "1ABC" and experimental["engineered"] == 1


def test_a_close_isoform_model_stands_in_for_the_whole_protein(tmp_path):
    with_short_exon = OURS[:30] + "W" * 5 + OURS[30:]     # 120 of our 125 residues are the model's
    sources = Sources(afdb={ACC: [afdb_model()]}, files={"https://afdb.test/AF-P12345-F1.cif": afdb_file()})

    (model,) = whole(tmp_path, sources, sequence=with_short_exon)["structures"]

    assert model["exact_sequence"] is False
    assert model["agreement"] == {"identity": 1.0, "coverage": 0.96}


def test_a_model_missing_much_of_the_protein_is_not_shown_for_it(tmp_path):
    with_long_exon = OURS[:30] + "W" * 20 + OURS[30:]     # the model lacks 20 of our 140 residues
    sources = Sources(afdb={ACC: [afdb_model()]}, files={"https://afdb.test/AF-P12345-F1.cif": afdb_file()})

    answer = whole(tmp_path, sources, sequence=with_long_exon)

    assert answer["structures"] == []
    assert "none close enough" in answer["notes"][-1] and "86% of it" in answer["notes"][-1]
    assert not any(call[0] == "download" for call in sources.calls)


def test_a_canonical_sequence_unlike_ours_keeps_the_pdb_out_of_a_whole_protein_answer(tmp_path):
    sources = both_tiers()
    sources.pdbe[ACC]["sequence"] = OURS[:60]              # half of our protein

    answer = whole(tmp_path, sources)

    assert [s["tier"] for s in answer["structures"]] == ["predicted"]
    assert any("differs from the stored protein" in n for n in answer["notes"])


def test_a_variant_answer_is_unchanged_by_the_whole_protein_mode(tmp_path):
    answer = run(tmp_path, both_tiers())

    assert answer["pdb_candidates"] == []
    assert all("agreement" not in s and s["residue"] for s in answer["structures"])


def test_of_two_entries_showing_about_as_much_the_sharper_is_chosen(tmp_path):
    sources = both_tiers()
    sources.pdbe[ACC]["data"] = [pdb_entry("1abc", resolution=3.3, observed=(5, 115)),   # 111 residues
                                 pdb_entry("2def", resolution=2.8, observed=(8, 115))]   # 108, same band
    sources.files["https://pdbe.test/2def.cif.gz"] = pdb_file(first=8, last=115)

    answer = whole(tmp_path, sources)

    assert answer["structures"][0]["id"] == "2DEF"
    assert [c["id"] for c in answer["pdb_candidates"]] == ["2DEF", "1ABC"]


def test_an_nmr_entry_has_no_resolution_and_does_not_rank_as_the_sharpest(tmp_path):
    sources = both_tiers()
    sources.pdbe[ACC]["data"] = [pdb_entry("1nmr", method="Solution NMR", resolution=0.0),
                                 pdb_entry("1abc", method="Electron Microscopy", resolution=4.0)]

    experimental = run(tmp_path, sources)["structures"][0]
    assert experimental["id"] == "1ABC"

    sources.pdbe[ACC]["data"] = [pdb_entry("1nmr", method="Solution NMR", resolution=0.0)]
    sources.files["https://pdbe.test/1nmr.cif.gz"] = pdb_file()
    answer = whole(tmp_path / "whole", sources)
    assert answer["structures"][0]["resolution"] is None
    assert answer["pdb_candidates"][0]["resolution"] is None
