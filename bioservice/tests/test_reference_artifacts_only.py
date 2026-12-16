"""Focused coverage for the artifact-only reference backfill mode."""
from pathlib import Path
import pytest

import pipelines.reference_genome as pipeline
from schemas import ReferenceGenomeRequest


@pytest.mark.parametrize("failure_stage", [None, "search", "index"])
def test_artifacts_only_writes_persistent_files_without_ingest_handoffs(
    tmp_path, monkeypatch, failure_stage
):
    accession = "GCF_TEST_ARTIFACTS.1"
    genome_dir = tmp_path / "genomes" / "fungi" / accession
    genome_dir.mkdir(parents=True)

    monkeypatch.setattr(pipeline.settings, "work_dir", tmp_path / "work")
    monkeypatch.setattr(
        pipeline,
        "getGenomeSummaryFromNCBI",
        lambda _accession: {
            "reports": [
                {
                    "assembly_info": {"assembly_level": "Chromosome"},
                    "organism": {"organism_name": "Test fungus", "tax_id": 1},
                }
            ]
        },
    )
    monkeypatch.setattr(pipeline, "_assembly_level", lambda *args, **kwargs: "Chromosome")
    monkeypatch.setattr(
        pipeline,
        "_extract_ncbi_report",
        lambda *args, **kwargs: {
            "species": "Test fungus",
            "organism_id": 1,
            "taxonomy": {"kingdom": "Fungi"},
            "gene_counts": {},
        },
    )
    monkeypatch.setattr(pipeline, "getTemplate", lambda _accession: {})
    monkeypatch.setattr(pipeline, "downloadGenomeDataset", lambda *args: None)
    monkeypatch.setattr(
        pipeline,
        "getGenomeSummary",
        lambda *args, **kwargs: (
            {"genome_summary": {"sequence_length": "4", "chromosome_count": 1}},
            {},
            1,
        ),
    )
    chr1_fna = tmp_path / "chr1.fna"
    chr1_fna.write_text(">chr1 test contig\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(
        pipeline,
        "getChromosomeData",
        lambda *args, **kwargs: (
            [{"chr_accession": "chr1", "sequence_length": 4, "fna_path": str(chr1_fna)}],
            {"cgview": {"sequence": {"contigs": [{"name": "chr1", "length": 4}]}}},
        ),
    )
    monkeypatch.setattr(pipeline, "fetch_sequence_report", lambda _: [
        {"refseq_accession": "chr1", "length": 4, "role": "assembled-molecule"}])
    # The map needs its gene features even when nothing is ingested, so the
    # gene-record pass runs; stubbed here, it is tested in test_gene_records.
    gene_record_calls = []

    def build_gene_artifacts(accession, files, **kwargs):
        gene_record_calls.append((files, kwargs["valid_seqids"]))
        return {
            "genes_jsonl": str(tmp_path / "work" / "genes.jsonl"), "genes_written": 0,
            "transcripts_jsonl": str(tmp_path / "work" / "transcripts.jsonl"), "transcripts_written": 0,
            "features": [], "stats": {}, "sources": {},
        }

    monkeypatch.setattr(pipeline, "build_gene_artifacts", build_gene_artifacts)
    monkeypatch.setattr(pipeline, "_attach_taxonomy", lambda *args: {})
    monkeypatch.setattr(pipeline, "resolve_taxonomy_group", lambda _tax: "fungi")
    monkeypatch.setattr(
        pipeline,
        "get_similarity_tsv_path",
        lambda *args: str(genome_dir / "similarity.tsv"),
    )
    monkeypatch.setattr(
        pipeline,
        "get_genome_data_dir",
        lambda *args: str(genome_dir),
    )

    def generate_similarity(*args, output_tsv_path, **kwargs):
        if failure_stage == "search":
            raise RuntimeError("similarity search tool failed")
        Path(output_tsv_path).write_text("query\ttarget\n", encoding="utf-8")
        return output_tsv_path

    def save_cgview(*args, **kwargs):
        path = genome_dir / "cgview.json.gz"
        path.write_bytes(b"cgview")
        return str(path)

    def build_signature(*args, **kwargs):
        path = genome_dir / "genome.sig"
        path.write_text("signature", encoding="utf-8")
        return path

    def build_proteome_signature(protein_fasta, accession, directory):
        assert Path(directory) == genome_dir, "beside the reference FASTA"
        path = Path(directory) / "proteome.sig"
        path.write_text("proteome", encoding="utf-8")
        return path

    import services.similarity_artifacts as similarity_artifacts
    monkeypatch.setattr(similarity_artifacts, "protein_catalog", lambda *args: {})
    def build_index(*args):
        if failure_stage == "index":
            raise ValueError("similarity index failed: missing or malformed artifact")
        return {}
    monkeypatch.setattr(similarity_artifacts, "build", build_index)
    monkeypatch.setattr(pipeline, "generate_similarity_data", generate_similarity)
    monkeypatch.setattr(pipeline, "save_cgview_json", save_cgview)
    monkeypatch.setattr(pipeline, "build_signature", build_signature)
    monkeypatch.setattr(pipeline, "build_proteome_signature", build_proteome_signature)
    monkeypatch.setattr(pipeline, "cleanupDatasets", lambda *args: None)

    # Stubbed rather than driven for real: this test is about which handoff files
    # an artifact-only run does and does not leave behind, and htslib is not
    # necessarily installed wherever it runs. tests/test_reference_fasta.py
    # exercises the writer itself against real bgzip and samtools.
    def write_fasta(accession, contigs, genome_dir, **kwargs):
        assert contigs == [("chr1", str(chr1_fna))]
        path = Path(genome_dir) / f"{accession}.fna.gz"
        path.write_bytes(b"bgzip")
        fai = Path(f"{path}.fai")
        fai.write_text("chr1\t4\t18\t60\t61\n", encoding="utf-8")
        return {
            "reference_fasta_path": str(path),
            "reference_fai_path": str(fai),
            "reference_fasta_md5": "0" * 32,
        }

    monkeypatch.setattr(pipeline, "write_reference_fasta", write_fasta)

    ingest_writes = []
    monkeypatch.setattr(
        pipeline,
        "_write_chromosomes_jsonl",
        lambda *args: ingest_writes.append("chromosomes"),
    )
    monkeypatch.setattr(
        pipeline,
        "_write_genome_summary_json",
        lambda *args: ingest_writes.append("summary"),
    )
    progress_updates = []
    monkeypatch.setattr(
        pipeline.rails_client,
        "update_progress",
        lambda *args: progress_updates.append(args),
    )

    result = pipeline.run(
        ReferenceGenomeRequest(
            job_id="artifact-backfill-test",
            accession=accession,
            artifacts_only=True,
        )
    )

    if failure_stage:
        assert result.success is False
        assert f"similarity {failure_stage}" in result.error
        assert result.artifacts == {}
        return
    assert result.success is True
    assert ingest_writes == []
    # Neither gene handoff is left for an ingest that will not happen.
    assert not (genome_dir / "genes.jsonl").exists()
    assert not (genome_dir / "transcripts.jsonl").exists()
    [(files, valid_seqids)] = gene_record_calls
    assert files["gff"].endswith("genomic.gff")
    assert valid_seqids == ["chr1"]
    assert progress_updates == []
    assert set(result.artifacts) == {
        "cgview_json_path",
        "similarity_tsv_path",
        "sourmash_signature_path",
        "proteome_signature_path",
        "reference_fasta_path",
        "reference_fai_path",
        "reference_fasta_md5",
        "artifact_dir",
    }
    assert all(Path(result.artifacts[key]).is_file() for key in (
        "cgview_json_path",
        "similarity_tsv_path",
        "sourmash_signature_path",
        "proteome_signature_path",
        "reference_fasta_path",
        "reference_fai_path",
    ))
    # The backfill records the FASTA on the genome summary too, so an ingest that
    # follows one knows where this genome's bases are.
    assert result.genome.reference_fasta_path == result.artifacts["reference_fasta_path"]
