import pytest

from services.reference_integrity import sequence_manifest, validate_build, validate_sequences


@pytest.fixture
def manifest():
    return sequence_manifest([
        {"refseq_accession": "NC_1.1", "genbank_accession": "CM_1.1", "length": 100,
         "role": "assembled-molecule", "assigned_molecule_location_type": "Chromosome"},
        {"refseq_accession": "NC_MT.1", "length": 20, "role": "assembled-molecule",
         "assigned_molecule_location_type": "Mitochondrion"},
        {"refseq_accession": "NW_1.1", "length": 50, "role": "unplaced-scaffold"},
    ], "GCF_TEST.1")


def test_report_retains_assembled_molecules_and_explicit_aliases(manifest):
    assert len(manifest["sequences"]) == 2
    validate_sequences(manifest, [("CM_1.1", 100), ("NC_MT.1", 20)], "test")


@pytest.mark.parametrize("rows,reason", [
    ([("NC_MT.1", 20)], "missing 1"),
    ([("NC_1.1", 0), ("NC_MT.1", 20)], "length differs"),
    ([("NC_1.1", 100), ("CM_1.1", 100), ("NC_MT.1", 20)], "duplicate"),
    ([("NW_1.1", 50)], "unexpected"),
])
def test_partial_wrong_length_duplicate_and_unexpected_sequences_fail(manifest, rows, reason):
    with pytest.raises(ValueError, match=reason):
        validate_sequences(manifest, rows, "test")


def test_rows_map_and_fasta_must_agree(manifest, tmp_path):
    rows = [{"chr_accession": "NC_1.1", "sequence_length": 100}, {"chr_accession": "NC_MT.1", "sequence_length": 20}]
    cgview = {"cgview": {"sequence": {"contigs": [{"name": "NC_1.1", "length": 100}, {"name": "NC_MT.1", "length": 20}]}}}
    fai = tmp_path / "ref.fai"
    fai.write_text("NC_1.1\t100\t0\t60\t61\nNC_MT.1\t20\t0\t60\t61\n")
    validate_build(manifest, rows, cgview, fai)
    fai.write_text("NC_MT.1\t20\t0\t60\t61\n")
    with pytest.raises(ValueError, match="FASTA index.*missing"):
        validate_build(manifest, rows, cgview, fai)


def test_empty_or_invalid_report_cannot_pass():
    with pytest.raises(ValueError, match="no assembled"):
        sequence_manifest([], "GCF_TEST.1")
    with pytest.raises(ValueError, match="Invalid"):
        sequence_manifest([{"refseq_accession": "NC_1.1", "role": "assembled-molecule"}], "GCF_TEST.1")
