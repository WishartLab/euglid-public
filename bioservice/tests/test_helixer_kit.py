"""The Helixer kit (benchmarks/helixer_kit.py): what it records about the
queries Helixer's authors did not hold out. Software checks, not validation data."""
from benchmarks import helixer_kit as hk


def assembly(accession, species):
    return {"accession": accession, "taxonomy": {"species": species}}


def test_a_query_helixer_was_trained_or_validated_on_is_marked():
    # The very assembly its authors list, then another assembly of a listed
    # species (strain and group names follow the binomial), then neither.
    assert hk.training_pool(assembly("GCF_000146045.2", "Saccharomyces cerevisiae S288C")) == "assembly"
    assert hk.training_pool(assembly("GCA_045517165.1", "Saccharomyces cerevisiae S288C")) == "species"
    assert hk.training_pool(assembly("GCF_034140825.1", "Oryza sativa Japonica Group")) == "species"
    assert hk.training_pool(assembly("GCF_000002765.6", "Plasmodium falciparum 3D7")) is None
    assert hk.training_pool(assembly("GCF_1.1", None)) is None


def test_the_training_note_counts_queries_and_names_its_source():
    rows = [{"query": "A", "helixer_training_pool": "assembly"}, {"query": "B", "helixer_training_pool": "species"},
            {"query": "C", "helixer_training_pool": None}]
    (note,) = hk.training_note(rows)
    assert note.startswith("Helixer's recall is not a held-out measurement: its authors trained or validated its "
                           "released models on the species of 2 of the 3 Helixer queries here (1 of them the very "
                           "assembly scored)")
    assert hk.SPLIT_SOURCE in note
    assert hk.training_note([{"query": "C", "helixer_training_pool": None}]) == []
