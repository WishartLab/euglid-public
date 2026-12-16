"""Assembly/annotation metadata and chromosome names from the NCBI reports.

Fixtures are the real `datasets summary genome accession GCF_000146045.2`
output (yeast R64, 2026-09-18) and its `--report sequence` companion, so the
field names and the string-encoded integers are exactly what the CLI emits.
"""
import json
from pathlib import Path

import pytest

import pipelines.assembly_metadata as pipeline
import pipelines.reference_genome as reference
from schemas import AssemblyMetadataRequest, GenomeSummaryPayload
from services.artifact_writer import write_chromosomes_jsonl
from services.assembly_metadata import (
    CHROMOSOME_METADATA_COLUMNS,
    assembly_metadata_from_report,
    attach_sequence_metadata,
    index_by_accession,
    is_organelle,
    normalize_sequence_rows,
)

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def yeast_summary():
    return json.loads((FIXTURES / "ncbi_yeast_assembly_summary.json").read_text())


@pytest.fixture
def yeast_sequence_rows():
    return json.loads((FIXTURES / "ncbi_yeast_sequence_report.json").read_text())["reports"]


def test_assembly_metadata_keeps_stats_info_and_annotation(yeast_summary):
    meta = assembly_metadata_from_report(yeast_summary["reports"][0])

    stats = meta["assembly_stats"]
    # NCBI ships these as strings; they must land as integers.
    assert stats["total_sequence_length"] == 12071326
    assert stats["total_ungapped_length"] == 12071326
    assert stats["scaffold_n50"] == 924431
    assert stats["contig_l50"] == 6
    assert stats["total_number_of_chromosomes"] == 16
    assert stats["number_of_organelles"] == 1
    assert stats["gc_percent"] == 38.5
    assert all(isinstance(v, (int, float)) for v in stats.values())

    info = meta["assembly_info"]
    assert info["assembly_name"] == "R64"
    assert info["assembly_level"] == "Complete Genome"
    assert info["submitter"] == "Saccharomyces Genome Database"
    assert info["release_date"] == "2014-12-17"
    assert info["refseq_category"] == "reference genome"
    assert info["synonym"] == "sacCer3"
    assert info["organelles"] == [
        {"description": "Mitochondrion", "submitter": "Saccharomyces Genome Database",
         "total_seq_length": "85779"}
    ]
    # Bulky free text is not persisted.
    assert "bioproject_lineage" not in info
    assert "paired_assembly" not in info

    ann = meta["annotation_info"]
    assert ann["name"] == "SGD R64-5-1"
    assert ann["provider"] == "SGD"
    assert ann["release_date"] == "2026-07-10"
    assert ann["busco"]["busco_lineage"] == "saccharomycetes_odb10"
    assert "stats" not in ann  # gene counts are read elsewhere
    assert meta["annotation_release"] == "SGD R64-5-1"


def test_assembly_metadata_tolerates_missing_blocks():
    meta = assembly_metadata_from_report({"organism": {"tax_id": 1}})
    assert meta == {
        "assembly_stats": {}, "assembly_info": {}, "annotation_info": {},
        "annotation_release": None,
    }
    assert assembly_metadata_from_report(None)["annotation_release"] is None


def test_sequence_rows_become_chromosome_columns(yeast_sequence_rows):
    rows = normalize_sequence_rows(yeast_sequence_rows)
    assert len(rows) == 17

    by_acc = {r["chr_accession"]: r for r in rows}
    two = by_acc["NC_001134.8"]
    assert two["name"] == "II"
    assert two["ucsc_name"] == "chrII"
    assert two["genbank_accession"] == "BK006936.2"
    assert two["role"] == "assembled-molecule"
    assert two["assembly_unit"] == "Primary Assembly"
    assert two["molecule_type"] == "Chromosome"
    assert two["length"] == 813184
    assert isinstance(two["sort_order"], int)

    mt = by_acc["NC_001224.1"]
    assert mt["name"] == "MT"
    assert mt["ucsc_name"] == "chrM"
    assert mt["assembly_unit"] == "non-nuclear"
    assert mt["molecule_type"] == "Mitochondrion"
    assert is_organelle(mt["molecule_type"])
    assert not is_organelle(two["molecule_type"])
    assert not is_organelle(None)


def test_sequence_rows_without_any_accession_are_dropped():
    rows = normalize_sequence_rows([
        {"chr_name": "Un", "role": "unplaced-scaffold"},
        {"genbank_accession": "CM000001.1", "chr_name": "1", "role": "assembled-molecule"},
        None,
    ])
    assert len(rows) == 1
    assert rows[0]["chr_accession"] is None
    assert rows[0]["genbank_accession"] == "CM000001.1"
    assert rows[0]["name"] == "1"


def test_padded_names_are_stored_trimmed():
    """GCF_029169275.2 (Apis cerana) reports chr_name " LG1"."""
    rows = normalize_sequence_rows([
        {"refseq_accession": "NC_083852.1", "chr_name": " LG1", "role": "assembled-molecule",
         "assigned_molecule_location_type": "Linkage Group"},
    ])
    assert rows[0]["name"] == "LG1"


def test_attach_metadata_matches_by_refseq_or_genbank_and_leaves_unknown_alone(yeast_sequence_rows):
    index = index_by_accession(normalize_sequence_rows(yeast_sequence_rows))

    refseq = attach_sequence_metadata({"chr_accession": "NC_001133.9", "sequence_length": 230218}, index)
    assert refseq["name"] == "I" and refseq["molecule_type"] == "Chromosome"

    genbank = attach_sequence_metadata({"chr_accession": "BK006935.2"}, index)
    assert genbank["name"] == "I"

    unknown = attach_sequence_metadata({"chr_accession": "NW_999.1"}, index)
    assert set(unknown) == {"chr_accession"}


def test_chromosomes_jsonl_carries_metadata_at_top_level(tmp_path):
    path = tmp_path / "chromosomes.jsonl"
    n = write_chromosomes_jsonl(str(path), [
        {"chr_accession": "NC_001224.1", "sequence_length": 85779, "adenine_count": 1,
         "name": "MT", "ucsc_name": "chrM", "genbank_accession": "KP263414.1",
         "role": "assembled-molecule", "assembly_unit": "non-nuclear",
         "molecule_type": "Mitochondrion", "fna_path": "/scratch/chrMT.fna"},
        {"chr_accession": "NC_000001.1", "sequence_length": 10},
    ])
    assert n == 2
    first, second = [json.loads(line) for line in path.read_text().splitlines()]
    for col in CHROMOSOME_METADATA_COLUMNS:
        assert col in first, col
        assert col not in first["meta"]
        assert col not in second
    assert first["name"] == "MT" and first["molecule_type"] == "Mitochondrion"
    assert "fna_path" not in first and "fna_path" not in first["meta"]


def test_extract_ncbi_report_includes_assembly_metadata(monkeypatch, yeast_summary):
    monkeypatch.setattr(reference, "getGenomeSummaryFromNCBI", lambda _acc: yeast_summary)
    monkeypatch.setattr(reference, "_fetch_taxonomy_classification", lambda _tax_id: {"kingdom": "Fungi"})

    report = reference._extract_ncbi_report("GCF_000146045.2")

    assert report["species"] == "Saccharomyces cerevisiae S288C"
    assert report["gene_counts"]["protein_coding"] == 6021
    assert report["annotation_release"] == "SGD R64-5-1"
    assert report["assembly_stats"]["scaffold_n50"] == 924431
    assert report["assembly_info"]["submitter"] == "Saccharomyces Genome Database"
    assert report["annotation_info"]["provider"] == "SGD"
    # and they fit the summary payload the Rails ingester reads
    payload = GenomeSummaryPayload(
        accession_number="GCF_000146045.2",
        assembly_stats=report["assembly_stats"],
        assembly_info=report["assembly_info"],
        annotation_info=report["annotation_info"],
        annotation_release=report["annotation_release"],
    )
    assert payload.model_dump()["annotation_release"] == "SGD R64-5-1"


def _with_common_name(summary, common_name):
    summary["reports"][0]["organism"]["common_name"] = common_name
    return summary


def test_a_strain_is_not_a_common_name(monkeypatch, yeast_summary, yeast_sequence_rows):
    """NCBI gives yeast R64 no common name, only `strain: S288C`. With the
    strain as the fallback, 195 genomes read "CSIRO-1", "17X" or "Israel"
    where the page shows a common name before the species."""
    monkeypatch.setattr(reference, "getGenomeSummaryFromNCBI", lambda _acc: yeast_summary)
    monkeypatch.setattr(reference, "_fetch_taxonomy_classification", lambda _tax_id: {})
    monkeypatch.setattr(pipeline, "getGenomeSummaryFromNCBI", lambda _acc: yeast_summary)
    monkeypatch.setattr(pipeline, "fetch_sequence_report", lambda _acc: yeast_sequence_rows)

    assert reference._extract_ncbi_report("GCF_000146045.2")["common_name"] is None

    result = pipeline.run(AssemblyMetadataRequest(job_id="am-test", accession="GCF_000146045.2"))
    assert result.success, result.error
    # Present and null, so the Rails refresh clears a strain stored earlier.
    assert "common_name" in result.genome and result.genome["common_name"] is None


def test_ncbis_common_name_is_kept(monkeypatch, yeast_summary, yeast_sequence_rows):
    summary = _with_common_name(yeast_summary, "baker's yeast")
    monkeypatch.setattr(reference, "getGenomeSummaryFromNCBI", lambda _acc: summary)
    monkeypatch.setattr(reference, "_fetch_taxonomy_classification", lambda _tax_id: {})
    monkeypatch.setattr(pipeline, "getGenomeSummaryFromNCBI", lambda _acc: summary)
    monkeypatch.setattr(pipeline, "fetch_sequence_report", lambda _acc: yeast_sequence_rows)

    assert reference._extract_ncbi_report("GCF_000146045.2")["common_name"] == "baker's yeast"
    assert pipeline.run(AssemblyMetadataRequest(job_id="am-test", accession="GCF_000146045.2")).genome["common_name"] == "baker's yeast"


def test_pipeline_returns_metadata_for_the_requested_contigs(monkeypatch, yeast_summary, yeast_sequence_rows):
    monkeypatch.setattr(pipeline, "getGenomeSummaryFromNCBI", lambda _acc: yeast_summary)
    monkeypatch.setattr(pipeline, "fetch_sequence_report", lambda _acc: yeast_sequence_rows)

    result = pipeline.run(AssemblyMetadataRequest(
        job_id="am-test", accession="GCF_000146045.2",
        chromosome_accessions=["NC_001133.9", "KP263414.1", "NW_MISSING.1"],
    ))

    assert result.success, result.error
    assert result.source_accession == "GCF_000146045.2"
    assert result.genome["annotation_release"] == "SGD R64-5-1"
    assert result.genome["assembly_stats"]["total_number_of_chromosomes"] == 16
    names = {c["chr_accession"]: c["name"] for c in result.chromosomes}
    assert names == {"NC_001133.9": "I", "NC_001224.1": "MT"}  # GenBank id matched the MT row
    assert result.stats == {
        "report_rows": 17, "matched": 2, "unmatched_requested": 1,
        "unmatched_sample": ["NW_MISSING.1"],
    }


def test_pipeline_returns_every_row_without_a_contig_filter(monkeypatch, yeast_summary, yeast_sequence_rows):
    monkeypatch.setattr(pipeline, "getGenomeSummaryFromNCBI", lambda _acc: yeast_summary)
    monkeypatch.setattr(pipeline, "fetch_sequence_report", lambda _acc: yeast_sequence_rows)

    result = pipeline.run(AssemblyMetadataRequest(job_id="am-test", accession="GCF_000146045.2"))

    assert result.success
    assert len(result.chromosomes) == 17
    assert result.stats["unmatched_requested"] == 0


def test_pipeline_falls_back_to_the_paired_accession(monkeypatch, yeast_summary, yeast_sequence_rows):
    seen = []

    def summary(acc):
        seen.append(acc)
        return {"reports": []} if acc.startswith("GCF_") else yeast_summary

    monkeypatch.setattr(pipeline, "getGenomeSummaryFromNCBI", summary)
    monkeypatch.setattr(pipeline, "fetch_sequence_report", lambda acc: yeast_sequence_rows if acc.startswith("GCA_") else [])

    result = pipeline.run(AssemblyMetadataRequest(
        job_id="am-test", accession="GCF_GONE.1", paired_accession="GCA_000146045.2",
    ))

    assert result.success
    assert seen == ["GCF_GONE.1", "GCA_000146045.2"]
    assert result.source_accession == "GCA_000146045.2"
    assert len(result.chromosomes) == 17


def test_pipeline_reports_a_missing_assembly_as_failure_not_crash(monkeypatch):
    monkeypatch.setattr(pipeline, "getGenomeSummaryFromNCBI", lambda _acc: {"reports": []})
    result = pipeline.run(AssemblyMetadataRequest(job_id="am-test", accession="GCF_NONE.1"))
    assert not result.success
    assert "no assembly report" in result.error

    def boom(_acc):
        raise TimeoutError("NCBI API connection error")

    monkeypatch.setattr(pipeline, "getGenomeSummaryFromNCBI", boom)
    result = pipeline.run(AssemblyMetadataRequest(job_id="am-test", accession="GCF_NONE.1"))
    assert not result.success
    assert result.error.startswith("TimeoutError")


@pytest.mark.parametrize("configured", ["", "  ", "."])
def test_no_proteomes_tsv_is_no_warning(monkeypatch, caplog, configured):
    """Unset, Path("") is the working directory, which exists; opening it logged
    "Taxonomy lookup failed ... Is a directory" on every reference build."""
    monkeypatch.setenv("REFERENCE_PROTEOMES_TSV", configured)
    with caplog.at_level("WARNING", logger="pipelines.reference_genome"):
        assert reference._attach_taxonomy({}, "GCF_000146045.2") == {}
    assert "Taxonomy lookup failed" not in caplog.text
