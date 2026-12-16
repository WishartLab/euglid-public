"""Tests for the submission-comparison path (upload FASTA vs matched reference).

The reference side's NCBI calls are mocked (as in test_minimap2_pipeline.py); the
query side is a real local upload FASTA. minimap2 runs for real, so the end-to-end
test skips when minimap2 isn't installed.

Run inside the euglid conda env:  cd bioservice && pytest tests/test_comparative_submission.py
"""
from __future__ import annotations

import gzip
import json
import random
from pathlib import Path

import pytest

from pipelines import comparative
from services.assembly_report import REPORT_FILES
from tools import minimap2 as mm2


def _rand(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _write_fasta(path: Path, records: dict[str, str]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        for name, seq in records.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    return path


def _read_fasta_records(path: Path):
    name, chunks = None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(chunks)
            name, chunks = line[1:].split()[0], []
        else:
            chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def _write_gzip_fasta(path: Path, records: dict[str, str]) -> Path:
    """Write gzip bytes to a canonical Rails-style `genome.fasta` path."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for name, seq in records.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
    return path


# --- _prepare_side (local side) — no minimap2 needed -----------------------

def test_prepare_side_local_builds_identity_map(tmp_path):
    upload = _write_fasta(tmp_path / "up.fa", {"c1": _rand(500, 1), "c2": _rand(400, 2)})
    fasta, lengths, name_map, meta = comparative._prepare_side(
        "user_jX", tmp_path / "w", local_fasta=upload, local_label="user_jX",
    )
    assert fasta == upload
    assert lengths == {"c1": 500, "c2": 400}
    assert name_map == {"c1": "c1", "c2": "c2"}  # identity: keep every contig, no rename
    assert meta["id"] == "user_jX"


def test_prepare_side_local_missing_fasta_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        comparative._prepare_side(
            "user_jX", tmp_path, local_fasta=tmp_path / "nope.fa", local_label="user_jX",
        )


def test_prepare_side_local_sniffs_gzip_without_gz_suffix(tmp_path):
    upload = _write_gzip_fasta(
        tmp_path / "genome.fasta",
        {"c1": _rand(500, 1), "c2": _rand(400, 2)},
    )

    fasta, lengths, name_map, _meta = comparative._prepare_side(
        "user_jGzip", tmp_path / "w", local_fasta=upload, local_label="user_jGzip",
    )

    assert fasta == upload
    assert lengths == {"c1": 500, "c2": 400}
    assert name_map == {"c1": "c1", "c2": "c2"}


def test_submission_cache_requires_both_json_artifacts(tmp_path, monkeypatch):
    out_dir = tmp_path / "uploads" / "jPartial"
    out_dir.mkdir(parents=True)
    (out_dir / "comparison.json").write_text('{"alignments": []}')
    upload = _write_fasta(tmp_path / "upload.fa", {"c1": _rand(500, 1)})
    monkeypatch.setattr(comparative, "have_minimap2", lambda: False)

    # A lone comparison.json can be left behind if metadata writing fails. It
    # must not be treated as a completed cache entry on retry.
    with pytest.raises(RuntimeError, match="minimap2 binary not found"):
        comparative.run_submission_comparison(
            reference_accession="GCF_000000001.1",
            upload_fasta_path=str(upload),
            job_id="jPartial",
            out_dir=str(out_dir),
        )


def test_progress_can_stream_reference_chromosome_names(monkeypatch):
    calls = []
    monkeypatch.setattr(
        comparative.rails_client,
        "update_progress",
        lambda *args, **kwargs: calls.append((args, kwargs)),
    )

    comparative._progress(
        "job_x", 70, "Reference genome ready",
        reference_details={"chromosome_names": ["1", "X", "MT"]},
    )

    assert calls == [(
        ("job_x", 70, "Reference genome ready"),
        {"reference_details": {"chromosome_names": ["1", "X", "MT"]}},
    )]


# --- run_submission_comparison (real minimap2) -----------------------------

@pytest.mark.skipif(not mm2.have_minimap2(), reason="minimap2 binary not on PATH")
def test_run_submission_comparison_writes_job_dir(tmp_path, monkeypatch):
    # Reference = two synthetic chromosomes; upload = same with ~1% SNPs so
    # minimap2 finds real alignments.
    ref = {"chr1": _rand(20_000, 1), "chr2": _rand(15_000, 2)}
    up = dict(ref)
    chunk = list(up["chr1"])
    rng = random.Random(9)
    for _ in range(150):
        i = rng.randrange(len(chunk))
        chunk[i] = rng.choice([b for b in "ACGT" if b != chunk[i]])
    up["chr1"] = "".join(chunk)
    # Reproduce the original failure exactly: gzip content stored at a path
    # without a `.gz` suffix. Both the length reader and real minimap2 must
    # accept it.
    upload = _write_gzip_fasta(tmp_path / "genome.fasta", up)

    # A submission must use the existing local reference and gene artifact.
    def fake_download(accession, work_dir):
        dest = Path(work_dir) / "ncbi_dataset" / "data" / accession
        dest.mkdir(parents=True, exist_ok=True)
        _write_fasta(dest / f"{accession}_genomic.fna", ref)

    monkeypatch.setattr(comparative, "downloadGenomeDataset", fake_download)
    monkeypatch.setattr(comparative, "_fetch_assembly_metadata",
                        lambda acc: {"id": acc, "name": acc, "taxon": "Ref"})
    monkeypatch.setattr(comparative, "fetchChromosomeAccessionMap",
                        lambda acc: {"chr1": "chr1", "chr2": "chr2"})
    unused_global_work_dir = tmp_path / "comparative_jobs"
    monkeypatch.setattr(comparative, "COMPARATIVE_JOBS_DIR", unused_global_work_dir)

    local_reference = _write_fasta(tmp_path / "reference.fa", ref)
    gene_file = tmp_path / "genes.jsonl"
    gene_file.write_text(json.dumps({"id": 1, "name": "GENE1", "contig": "chr1", "start": 1000, "stop": 2000, "strand": 1}) + "\n")
    monkeypatch.setattr(comparative, "downloadGenomeDataset", lambda *args: pytest.fail("Unexpected reference download"))
    progress = []
    monkeypatch.setattr(comparative.rails_client, "update_progress",
                        lambda *args, **kwargs: progress.append((args, kwargs)))
    out_dir = tmp_path / "uploads" / "jX"
    result = comparative.run_submission_comparison(
        reference_accession="GCF_000000001.1",
        upload_fasta_path=str(upload),
        job_id="jX",
        reference_fasta_path=str(local_reference),
        reference_genes_path=str(gene_file),
        out_dir=str(out_dir),
        pipeline_parameters={"min_alignment_length_for_json": 100},
        # The catalogue's names; chr2 stands in for a mitochondrion here.
        reference_provenance={"reference_contigs": [
            {"accession": "chr2", "name": "MT", "molecule_type": "Mitochondrion"}]},
    )

    assert result.cached is False
    assert result.alignment_count > 0
    # The status page states the length of the FASTA aligned against, and the
    # catalogue's names where it has them.
    details = [kwargs["reference_details"] for _, kwargs in progress if kwargs.get("reference_details")]
    assert details == [{"chromosome_names": ["chr1", "MT"], "sequence_length": 35_000}]

    comp = out_dir / "comparison.json"
    assert comp.exists()
    assert (out_dir / "comparison.metadata.json").exists()
    gene_result = json.loads((out_dir / "genes.json").read_text())
    assert gene_result["summary"]["supported_genes"] == 1
    assert gene_result["genes"][0]["start"] == 1000
    assert gene_result["genes"][0]["identity"] > 0.98
    assert not unused_global_work_dir.exists()
    assert list(out_dir.glob(".comparison-work-*")) == []

    payload = json.loads(comp.read_text())
    assert payload["format"] == "cgview-comparative-v1"
    # The upload ring is labeled user_<job_id> (not an accession).
    assert "user_jX" in payload["source_accessions"]["canonical"]
    # Every alignment references a chromosome that exists on both sides.
    tgt = {c["name"] for c in payload["target"]["chromosomes"]}
    qry = {c["name"] for c in payload["query"]["chromosomes"]}
    for aln in payload["alignments"]:
        assert aln["target"]["chr"] in tgt
        assert aln["query"]["chr"] in qry


@pytest.mark.skipif(not mm2.have_minimap2(), reason="minimap2 binary not on PATH")
def test_run_submission_comparison_is_cached_on_rerun(tmp_path, monkeypatch):
    ref = {"chr1": _rand(8_000, 1), "chr2": _rand(6_000, 2)}
    upload = _write_fasta(tmp_path / "upload.fa", ref)

    def fake_download(accession, work_dir):
        dest = Path(work_dir) / "ncbi_dataset" / "data" / accession
        dest.mkdir(parents=True, exist_ok=True)
        _write_fasta(dest / f"{accession}_genomic.fna", ref)

    monkeypatch.setattr(comparative, "downloadGenomeDataset", fake_download)
    monkeypatch.setattr(comparative, "_fetch_assembly_metadata",
                        lambda acc: {"id": acc, "name": acc})
    monkeypatch.setattr(comparative, "fetchChromosomeAccessionMap",
                        lambda acc: {"chr1": "chr1", "chr2": "chr2"})

    gene_file = tmp_path / "genes.jsonl"
    gene_file.write_text(json.dumps({"id": 1, "name": "GENE1", "contig": "chr1", "start": 1000, "stop": 2000, "strand": 1}) + "\n")
    out_dir = tmp_path / "uploads" / "jY"
    kwargs = dict(reference_accession="GCF_000000002.1", upload_fasta_path=str(upload),
                  job_id="jY", out_dir=str(out_dir),
                  reference_fasta_path=str(upload), reference_genes_path=str(gene_file),
                  pipeline_parameters={"min_alignment_length_for_json": 100})

    first = comparative.run_submission_comparison(**kwargs)
    assert first.cached is False
    second = comparative.run_submission_comparison(**kwargs)
    assert second.cached is True  # existing comparison.json short-circuits


@pytest.mark.parametrize("contents", [">\nACGT\n", ">c1\nACGT\n>c1\nACGT\n", ">c1\n", ">c1\nPROTEIN\n", "ACGT\n>c1\nACGT\n"])
def test_bad_fasta_fails_explicitly(tmp_path, contents):
    path = tmp_path / "bad.fa"
    path.write_text(contents)
    with pytest.raises(ValueError):
        comparative._read_fasta_lengths(path)


def _local_inputs(tmp_path):
    fasta = _write_fasta(tmp_path / "ref.fa", {"chr1": _rand(500, 1)})
    genes = tmp_path / "reference_genes.jsonl"
    genes.write_text(json.dumps({"id": 1, "name": "G", "contig": "chr1", "start": 1, "stop": 100, "strand": 1}))
    return dict(reference_accession="GCF_000000001.1", upload_fasta_path=str(fasta),
                reference_fasta_path=str(fasta), reference_genes_path=str(genes),
                job_id="failure", out_dir=str(tmp_path / "out"))


def test_alignment_runs_without_a_time_limit_and_a_failure_cleans_workspace(tmp_path, monkeypatch):
    kwargs = _local_inputs(tmp_path)
    monkeypatch.setattr(comparative, "have_minimap2", lambda: True)
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)
    def killed(**args):
        # run_minimap2 waits as long as minimap2 takes when no timeout is given.
        assert "timeout" not in args
        assert args["eqx"] is True
        raise RuntimeError("minimap2 failed (rc=-9)")
    monkeypatch.setattr(comparative, "run_minimap2", killed)
    with pytest.raises(RuntimeError, match="rc=-9"):
        comparative.run_submission_comparison(**kwargs)
    assert list((tmp_path / "out").glob(".comparison-work-*")) == []
    assert not (tmp_path / "out" / "comparison.metadata.json").exists()
    receipt = json.loads((tmp_path / "out" / "run.receipt.json").read_text())
    assert receipt["outcome"] == "failed" and "comparison_budget_seconds" not in receipt


def test_the_comparison_reads_this_hosts_copy_of_the_upload(tmp_path, monkeypatch):
    kwargs = _local_inputs(tmp_path)
    monkeypatch.setattr(comparative.settings, "work_dir", tmp_path / "work")
    monkeypatch.setattr(comparative.settings, "upload_copies_min_free_bytes", 0)
    monkeypatch.setattr(comparative.upload_copies, "filesystem_type", lambda path, mounts=None: "nfs4")
    comparative.upload_copies.start(kwargs["job_id"], Path(kwargs["upload_fasta_path"])).join(timeout=10)
    copy = comparative.upload_copies.local_copy(kwargs["job_id"], kwargs["upload_fasta_path"])
    monkeypatch.setattr(comparative, "have_minimap2", lambda: True)
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)
    read = []
    def stop(**args):
        read.append(args["query_fasta"])
        raise RuntimeError("stopped after reading")
    monkeypatch.setattr(comparative, "run_minimap2", stop)

    with pytest.raises(RuntimeError, match="stopped"):
        comparative.run_submission_comparison(**kwargs)

    assert copy is not None and read == [copy]
    receipt = json.loads((tmp_path / "out" / "run.receipt.json").read_text())
    assert receipt["upload_local_copy"] is True
    # the original still identifies the input
    assert receipt["request_identity"]["inputs"]["upload_fasta_path"]["path"] == kwargs["upload_fasta_path"]


def test_no_alignments_fail_instead_of_empty_success(tmp_path, monkeypatch):
    kwargs = _local_inputs(tmp_path)
    monkeypatch.setattr(comparative, "have_minimap2", lambda: True)
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)
    monkeypatch.setattr(comparative, "run_minimap2", lambda **args: args["output_paf"].touch())
    with pytest.raises(ValueError, match="No assembly alignments"):
        comparative.run_submission_comparison(**kwargs)
    assert not (tmp_path / "out" / "genes.json").exists()


def test_missing_reference_annotation_fails_before_alignment(tmp_path, monkeypatch):
    kwargs = _local_inputs(tmp_path)
    Path(kwargs["reference_genes_path"]).unlink()
    monkeypatch.setattr(comparative, "have_minimap2", lambda: True)
    monkeypatch.setattr(comparative, "run_minimap2", lambda **args: pytest.fail("Alignment must not start"))
    with pytest.raises(FileNotFoundError, match="Reference gene artifact"):
        comparative.run_submission_comparison(**kwargs)


# --- both evidence tracks through run_submission_comparison ----------------

from services.submission_genes import translate  # noqa: E402
from tests.test_submission_proteins import _mitochondrial_orf  # noqa: E402
from tools import miniprot as mp  # noqa: E402


def _orf(seed, codons=198):
    rng = random.Random(seed)
    sense = [c for c in (a + b + d for a in "TCAG" for b in "TCAG" for d in "TCAG") if translate(c) != "*"]
    return "ATG" + "".join(rng.choice(sense) for _ in range(codons)) + "TAA"


def _two_track_inputs(tmp_path):
    """Reference with a coding gene on chr1 and one on a scaffold absent from
    the local FASTA; upload carries both ORFs, so the second gene can only be
    placed by its protein."""
    orf1, orf2 = _orf(11), _orf(12)
    ref = {"chr1": _rand(5000, 1) + orf1 + _rand(5000, 2), "chr2": _rand(4000, 3) + orf2 + _rand(4000, 4)}
    upload = _write_fasta(tmp_path / "upload.fa", ref)
    reference = _write_fasta(tmp_path / "reference.fa", ref)
    genes = tmp_path / "genes.jsonl"
    genes.write_text(
        json.dumps({"id": 1, "name": "GENE1", "contig": "chr1", "start": 4801, "stop": 5800, "strand": 1,
                    "cds": [[5001, 5600]], "product": "kinase 1", "uniprot_accession": "P00001"}) + "\n"
        + json.dumps({"id": 2, "name": "GENE2", "contig": "scaffold_x", "start": 1, "stop": 600, "strand": 1,
                      "cds": [[1, 600]], "product": "kinase 2"}) + "\n"
    )
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(f">1\n{translate(orf1).rstrip('*')}\n>2\n{translate(orf2).rstrip('*')}\n")
    return dict(reference_accession="GCF_000000001.1", upload_fasta_path=str(upload), job_id="jTwo",
                reference_fasta_path=str(reference), reference_genes_path=str(genes),
                reference_proteins_path=str(proteins), out_dir=str(tmp_path / "out"),
                pipeline_parameters={"min_alignment_length_for_json": 100})


@pytest.mark.skipif(not (mm2.have_minimap2() and mp.have_miniprot()), reason="minimap2 and miniprot required")
def test_copies_in_the_reference_share_the_uploads_one_locus(tmp_path, monkeypatch):
    """A polyploid reference: GENE1 and two more copies of it on sequences the
    local FASTA lacks. The upload has one copy, where all three proteins align."""
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)
    kwargs = _two_track_inputs(tmp_path)
    protein = translate(_orf(11)).rstrip("*")
    copies = {2: protein[:50] + "A" + protein[51:], 3: protein[:90] + "AA" + protein[92:]}
    Path(kwargs["reference_genes_path"]).write_text("".join(json.dumps(row) + "\n" for row in (
        {"id": 1, "name": "GENE1", "contig": "chr1", "start": 4801, "stop": 5800, "strand": 1, "cds": [[5001, 5600]]},
        {"id": 2, "name": "GENE1-B", "contig": "subgenome_b", "start": 1, "stop": 600, "strand": 1, "cds": [[1, 600]]},
        {"id": 3, "name": "GENE1-C", "contig": "subgenome_c", "start": 1, "stop": 600, "strand": 1, "cds": [[1, 600]]})))
    Path(kwargs["reference_proteins_path"]).write_text(
        f">1\n{protein}\n" + "".join(f">{gene_id}\n{sequence}\n" for gene_id, sequence in copies.items()))

    comparative.run_submission_comparison(**kwargs)

    out = tmp_path / "out"
    payload = json.loads((out / "genes.json").read_text())
    (gene,) = payload["genes"]
    assert gene["reference_id"] == 1 and gene["evidence"] == ["nucleotide", "protein"]
    assert [other["name"] for other in gene["also_matches"]] == ["GENE1-B", "GENE1-C"]
    assert [(g["reference_id"], g["locus_gene"]["name"], g["contig"]) for g in payload["shared_locus"]] == [
        (2, "GENE1", "chr1"), (3, "GENE1", "chr1")]
    assert payload["locus_policy"]["method"] == "one-gene-per-locus-v1"
    metadata = json.loads((out / "comparison.metadata.json").read_text())
    assert metadata["pipeline_parameters"]["locus_resolution"]["min_cds_overlap_of_shorter"] == 0.5
    summary = payload["summary"]
    assert (summary["supported_genes"], summary["shared_locus_genes"], summary["unsupported_genes"]) == (1, 2, 0)
    assert summary["evidence"] == {"nucleotide": 0, "protein": 0, "nucleotide+protein": 1}
    assert summary["cds_status"]["intact"] == 1, "only the gene holding the locus is assessed"
    report = json.loads((out / "assembly.report.json").read_text())
    assert report["gene_summary"]["shared_locus_genes"] == 2
    assert {name: row["outcomes"] for name, row in report["genes_by_reference_chromosome"].items()} == {
        "chr1": {"candidate": 1}, "subgenome_b": {"shared_locus": 1}, "subgenome_c": {"shared_locus": 1}}
    rows = (out / "unsupported_genes.tsv").read_text().splitlines()
    assert len(rows) == 3 and all("locus_held_by_another_reference_gene" in row for row in rows[1:])
    gff = (out / "transferred_genes.gff3").read_text()
    assert gff.count("\tgene\t") == 1 and "also_matches=GENE1-B,GENE1-C" in gff
    (feature,) = [f for f in json.loads((out / "submission.cgview.json").read_text())["cgview"]["features"]
                  if f["source"] == "transferred-gene"]
    assert feature["meta"]["also_matches"] == ["GENE1-B", "GENE1-C"]


@pytest.mark.skipif(not (mm2.have_minimap2() and mp.have_miniprot()), reason="minimap2 and miniprot required")
def test_both_tracks_annotate_the_upload(tmp_path, monkeypatch):
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)
    kwargs = _two_track_inputs(tmp_path)

    comparative.run_submission_comparison(**kwargs)

    payload = json.loads((tmp_path / "out" / "genes.json").read_text())
    assert payload["format"] == "submission-genes-v3"
    by_id = {g["reference_id"]: g for g in payload["genes"]}
    gene1, gene2 = by_id[1], by_id[2]
    assert gene1["evidence"] == ["nucleotide", "protein"]
    assert gene1["cds"]["status"] == "intact" and gene1["cds"]["segments"] == [[5001, 5600]]
    assert gene1["protein"]["agrees_with_nucleotide"] is True
    assert gene1["product"] == "kinase 1" and gene1["uniprot_accession"] == "P00001"
    # GENE2 lives on a reference scaffold the FASTA lacks: nucleotide projection
    # can never reach it, the protein track still places it on upload chr2.
    assert gene2["evidence"] == ["protein"]
    assert (gene2["contig"], gene2["start"], gene2["stop"]) == ("chr2", 4001, 4600)
    assert gene2["identity"] is None
    # With no reference contig to project from, the protein alignment itself is
    # the coding model, and this copy still reads through cleanly.
    assert gene2["cds"]["source"] == "protein_alignment" and gene2["cds"]["status"] == "intact"
    assert gene1["cds"]["source"] == "reference_model" and gene1["cds"]["reference_start_codon"] == "ATG"
    summary = payload["summary"]
    assert summary["supported_genes"] == 2 and summary["unplaced_reference_genes"] == 1
    assert summary["evidence"] == {"nucleotide": 0, "protein": 1, "nucleotide+protein": 1}
    assert summary["cds_status"]["intact"] == 2
    assert summary["ambiguous_genes"] == 0 and payload["ambiguous"] == []
    assert payload["protein_track"]["status"] == "completed"
    assert payload["protein_track"]["placed_genes"] == 2
    metadata = json.loads((tmp_path / "out" / "comparison.metadata.json").read_text())
    assert metadata["software_versions"]["miniprot"]
    assert metadata["pipeline_parameters"]["protein_placement"]["method"] == "miniprot-protein-strand-cds-v4"
    assert gene2["span"] is None, "its reference has no untranslated sequence to add"
    assert list((tmp_path / "out").glob(".comparison-work-*")) == []
    # Both read intact, so both proteins are in transferred_proteins.faa, as the upload translates them.
    faa = (tmp_path / "out" / "transferred_proteins.faa").read_text()
    records = {block.split("\n", 1)[0].split()[0]: block.split("\n", 1)[1].replace("\n", "")
               for block in faa.split(">")[1:]}
    assert records == {"candidate_1": translate(_orf(11)).rstrip("*"), "candidate_2": translate(_orf(12)).rstrip("*")}
    report = json.loads((tmp_path / "out" / "assembly.report.json").read_text())
    receipt = json.loads((tmp_path / "out" / "run.receipt.json").read_text())
    assert "transferred_proteins.faa" in report["downloads"] and "transferred_proteins.faa" in receipt["artifacts"]
    gff = (tmp_path / "out" / "transferred_genes.gff3").read_text()
    assert gff.count("\tmRNA\t") == 2 and gff.count("valid_ORF=true") == 2
    # Two genes make no collinear block of three: the view stays on the alignment.
    gene_order = json.loads((tmp_path / "out" / "comparison.json").read_text())["gene_order"]
    assert (gene_order["blocks"], gene_order["default"], gene_order["genes"]) == ([], "alignment", 2)
    assert report["gene_order"] == {"genes": 2, "genes_in_blocks": 0, "default": "alignment",
                                    "reason": gene_order["reason"], "blocks": 0, "method": "gene-order-collinear-v1"}


@pytest.mark.skipif(not (mm2.have_minimap2() and mp.have_miniprot()), reason="minimap2 and miniprot required")
def test_a_mitochondrial_gene_keeps_its_own_genetic_code_on_the_protein_track(tmp_path, monkeypatch):
    """A TGA is tryptophan in a mitochondrial gene. miniprot reading it as a
    stop, under the standard code, made the gene's agreeing protein evidence
    turn an intact copy into a premature stop."""
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)
    orf, mito_orf = _orf(11), _mitochondrial_orf()
    ref = {"chr1": _rand(5000, 1) + orf + _rand(5000, 2), "chrM": _rand(2000, 5) + mito_orf + _rand(2000, 6)}
    upload = _write_fasta(tmp_path / "upload.fa", ref)
    reference = _write_fasta(tmp_path / "reference.fa", ref)
    genes = tmp_path / "genes.jsonl"
    mito_end = 2000 + len(mito_orf)
    genes.write_text(
        json.dumps({"id": 1, "name": "GENE1", "contig": "chr1", "start": 4801, "stop": 5800, "strand": 1,
                    "cds": [[5001, 5600]]}) + "\n"
        + json.dumps({"id": 2, "name": "COX1", "contig": "chrM", "start": 2001, "stop": mito_end, "strand": 1,
                      "cds": [[2001, mito_end]], "transl_table": 5}) + "\n"
    )
    proteins = tmp_path / "proteins.faa"
    proteins.write_text(f">1\n{translate(orf).rstrip('*')}\n>2\n{translate(mito_orf, 5).rstrip('*')}\n")

    comparative.run_submission_comparison(
        reference_accession="GCF_000000001.1", upload_fasta_path=str(upload), job_id="jMito",
        reference_fasta_path=str(reference), reference_genes_path=str(genes),
        reference_proteins_path=str(proteins), out_dir=str(tmp_path / "out"),
        pipeline_parameters={"min_alignment_length_for_json": 100})

    by_id = {g["reference_id"]: g for g in json.loads((tmp_path / "out" / "genes.json").read_text())["genes"]}
    mito = by_id[2]
    assert mito["evidence"] == ["nucleotide", "protein"] and mito["protein"]["agrees_with_nucleotide"] is True
    assert mito["protein"]["stop_codons"] == 0
    assert mito["cds"]["status"] == "intact" and mito["cds"]["assessment"]["protein_internal_stops"] == 0
    assert by_id[1]["cds"]["status"] == "intact"
    stage = next(s for s in json.loads((tmp_path / "out" / "run.receipt.json").read_text())["stages"]
                 if s["name"] == "miniprot_alignment")
    assert stage["parameters"]["genetic_codes"] == [{"translation_table": 1, "proteins": 1},
                                                    {"translation_table": 5, "proteins": 1}]
    gff = (tmp_path / "out" / "protein_alignment.gff3").read_text()
    assert gff.count("##gff-version") == 1 and "ID=MPT5_" in gff


@pytest.mark.skipif(not (mm2.have_minimap2() and mp.have_miniprot()), reason="minimap2 and miniprot required")
def test_windowed_alignment_gives_the_same_result_as_whole_sequences(tmp_path, monkeypatch):
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)
    results = {}
    for run in ("whole", "windowed"):
        if run == "windowed":
            # both upload sequences (10.6 and 8.6 kb) cross several window middles
            monkeypatch.setenv("MINIMAP2_WINDOW_BP", "4000")
            monkeypatch.setenv("MINIMAP2_WINDOW_OVERLAP_BP", "1000")
        (tmp_path / run).mkdir()
        kwargs = _two_track_inputs(tmp_path / run)
        comparative.run_submission_comparison(**kwargs)
        out = tmp_path / run / "out"
        stage = next(s for s in json.loads((out / "run.receipt.json").read_text())["stages"]
                     if s["name"] == "minimap2_alignment")
        rows = [line.split("\t") for line in (out / "alignment.paf").read_text().splitlines()]
        results[run] = {"windowing": stage["windowing"],
                        "alignments": sorted(row[:11] + [row[-1]] for row in rows),
                        "genes": json.loads((out / "genes.json").read_text())}

    assert results["whole"]["windowing"] == {"windowed_sequences": 0}
    assert results["windowed"]["windowing"]["windowed_sequences"] == 2
    assert results["windowed"]["windowing"]["joined"] > 0
    assert results["windowed"]["alignments"] == results["whole"]["alignments"]
    for key in ("genes", "ambiguous", "summary", "protein_track"):
        assert results["windowed"]["genes"][key] == results["whole"]["genes"][key]


def _stub_alignment(monkeypatch, tmp_path):
    """Skip real minimap2: emit one perfect alignment of upload chr1 to chr1."""
    def fake_minimap2(**args):
        args["output_paf"].write_text(
            "chr1\t10600\t0\t10600\t+\tchr1\t10600\t0\t10600\t10600\t10600\t60\ttp:A:P\tcg:Z:10600=\n"
        )
    monkeypatch.setattr(comparative, "have_minimap2", lambda: True)
    monkeypatch.setattr(comparative, "run_minimap2", fake_minimap2)
    monkeypatch.setattr(comparative, "_progress", lambda *args, **kw: None)


class _Miniprot:
    """start_miniprot's stand-in: when the run is collected, ``write(gff)``
    makes its GFF3, or raises as a failed run would."""

    def __init__(self, write, output_gff, **_args):
        self.write, self.output_gff, self.wall_seconds = write, output_gff, 0.5
        self.waits, self.stopped = [], False

    def wait(self, timeout=None):
        self.waits.append(timeout)
        self.write(self.output_gff)
        return self.output_gff

    def stop(self):
        self.stopped = True


def _fake_miniprot(monkeypatch, write):
    """The runs started, in order."""
    runs = []
    def start(**args):
        runs.append(_Miniprot(write, **args))
        return runs[-1]
    monkeypatch.setattr(comparative, "have_miniprot", lambda: True)
    monkeypatch.setattr(comparative, "start_miniprot", start)
    return runs


@pytest.mark.parametrize("scenario,expected_status", [
    ("no_binary", "unavailable"), ("no_proteins", "unavailable"),
])
def test_protein_track_omissions_are_recorded_explicitly(tmp_path, monkeypatch, scenario, expected_status):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    monkeypatch.setattr(comparative, "have_miniprot", lambda: True)
    monkeypatch.setattr(comparative, "start_miniprot", lambda **a: pytest.fail("miniprot must not run"))
    if scenario == "no_binary":
        monkeypatch.setattr(comparative, "have_miniprot", lambda: False)
    elif scenario == "no_proteins":
        kwargs["reference_proteins_path"] = None

    result = comparative.run_submission_comparison(**kwargs)

    assert result.cached is False
    payload = json.loads((tmp_path / "out" / "genes.json").read_text())
    assert payload["protein_track"]["status"] == expected_status
    assert payload["protein_track"]["reason"]
    assert payload["protein_track"]["placed_genes"] == 0
    # The nucleotide track is unaffected: GENE1 is still an intact candidate.
    assert [g["evidence"] for g in payload["genes"]] == [["nucleotide"]]
    assert payload["genes"][0]["cds"]["status"] == "intact"
    assert (tmp_path / "out" / "comparison.metadata.json").exists()


def test_protein_track_runs_without_a_time_limit(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    runs = _fake_miniprot(monkeypatch, lambda gff: gff.write_text(""))

    comparative.run_submission_comparison(**kwargs)

    assert runs[0].waits == [None]
    track = json.loads((tmp_path / "out" / "genes.json").read_text())["protein_track"]
    assert track["status"] == "completed" and "timeout_seconds" not in track["parameters"]
    metadata = json.loads((tmp_path / "out" / "comparison.metadata.json").read_text())
    assert "alignment_timeout_seconds" not in metadata["pipeline_parameters"]


def test_protein_tool_failure_fails_the_job(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    def broken(gff):
        raise RuntimeError("miniprot failed (rc=1): boom")
    _fake_miniprot(monkeypatch, broken)

    with pytest.raises(RuntimeError, match="miniprot failed"):
        comparative.run_submission_comparison(**kwargs)

    assert not (tmp_path / "out" / "genes.json").exists()
    assert not (tmp_path / "out" / "comparison.metadata.json").exists()


def test_missing_protein_artifact_fails_explicitly(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    Path(kwargs["reference_proteins_path"]).unlink()
    with pytest.raises(FileNotFoundError, match="Reference protein artifact"):
        comparative.run_submission_comparison(**kwargs)


# --- reference contig lengths from the .fai index ---------------------------

def test_reference_lengths_come_from_the_fai_when_supplied(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "ref.fa", {"chr1": _rand(300, 1), "chr2": _rand(200, 2)})
    fai = tmp_path / "ref.fa.fai"
    fai.write_text("chr1\t300\t6\t60\t61\nchr2\t200\t318\t60\t61\n")
    monkeypatch.setattr(comparative, "_read_fasta_lengths",
                        lambda *a, **k: pytest.fail("the reference must not be re-parsed"))

    _fasta, lengths, name_map, _meta = comparative._prepare_side(
        "GCF_1", tmp_path, local_fasta=fasta, local_label="GCF_1", local_fai=fai,
    )

    assert lengths == {"chr1": 300, "chr2": 200}
    assert name_map == {"chr1": "chr1", "chr2": "chr2"}


@pytest.mark.parametrize("contents", ["", "chr1\tabc\t6\n", "chr1\t0\t6\n", "chr1\t10\t6\nchr1\t10\t6\n", "chr1\n"])
def test_malformed_fai_is_rejected(tmp_path, contents):
    fai = tmp_path / "ref.fa.fai"
    fai.write_text(contents)
    with pytest.raises(ValueError):
        comparative._read_fai_lengths(fai)


def test_missing_fai_fails_before_alignment(tmp_path, monkeypatch):
    kwargs = _local_inputs(tmp_path)
    kwargs["reference_fai_path"] = str(tmp_path / "missing.fai")
    monkeypatch.setattr(comparative, "have_minimap2", lambda: True)
    monkeypatch.setattr(comparative, "run_minimap2", lambda **args: pytest.fail("Alignment must not start"))
    with pytest.raises(FileNotFoundError, match="FASTA index"):
        comparative.run_submission_comparison(**kwargs)


def test_report_uses_full_alignments_and_receipt_survives_upload_removal(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    kwargs['pipeline_parameters'] = {'min_alignment_length_for_json': 1_000_000}
    kwargs['reference_provenance'] = {'annotation_release': 'test-release', 'reference_contigs': [
        {'accession': 'chr1', 'name': 'I', 'molecule_type': 'Chromosome'},
        {'accession': 'chr2', 'name': 'MT', 'molecule_type': 'Mitochondrion'}]}
    comparative.run_submission_comparison(**kwargs)
    directory = tmp_path / 'out'
    report = json.loads((directory / 'assembly.report.json').read_text())
    assert report['alignment']['alignment_count'] == 1
    assert report['reference_contigs']['chr2'] == {'name': 'MT', 'molecule_type': 'Mitochondrion'}
    assert report['organelles']['count'] == 0  # the upload's chr1 aligns to the nuclear chr1
    assert json.loads((directory / 'comparison.json').read_text())['alignments'] == []
    receipt = json.loads((directory / 'run.receipt.json').read_text())
    assert receipt['outcome'] == 'completed'
    assert receipt['reference']['annotation_release'] == 'test-release'
    assert receipt['inputs']['upload']['value']
    assert receipt['software_versions']['sourmash'] is None  # not the current installed version
    assert all(s['wall_seconds'] is not None for s in receipt['stages'])
    Path(kwargs['upload_fasta_path']).unlink()
    assert (directory / 'alignment.paf').read_text().startswith('chr1\t')
    assert (directory / 'transferred_genes.gff3').is_file()
    # v3: long unaligned regions go to a TSV and candidate differences to
    # BEDPE; v4 adds the submission's own map. Every required file is
    # checksummed in the receipt before metadata marks the result complete.
    assert report['format'] == 'assembly-report-v4'
    assert 'largest_unaligned_regions' in report['alignment']['upload']
    assert set(report['differences']['counts']) == {'inversion', 'translocation', 'duplication', 'insertion', 'deletion'}
    assert (directory / 'unaligned_regions.tsv').read_text().startswith('side\tsequence\tstart\tend')
    assert (directory / 'assembly_differences.bedpe').read_text().startswith('#chrom1\tstart1')
    assert set(REPORT_FILES) - {'run.receipt.json'} <= set(receipt['artifacts'])
    assert 'submission.cgview.json' in report['downloads']
    metadata = json.loads((directory / 'comparison.metadata.json').read_text())
    assert metadata['report_format'] == 'assembly-report-v4'
    # The map holds both uploaded sequences, the unaligned chr2 too, with GC
    # measured in the reading-frame pass while the upload was still on disk.
    submission_map = json.loads((directory / 'submission.cgview.json').read_text())
    assert submission_map['built_from'] == 'pipeline'
    contigs = submission_map['cgview']['sequence']['contigs']
    assert [c['name'] for c in contigs] == ['chr1', 'chr2']
    [plot] = submission_map['cgview']['plots']
    assert plot['positions'][0] == 1 and contigs[0]['length'] + 1 in plot['positions']
    assert submission_map['layers']['gc_content']['recorded'] is True
    assert {f['source'] for f in submission_map['cgview']['features']} == {'transferred-gene'}
    # Its alignment layer shows what the comparison views show: here the
    # display filter (1 Mb) leaves none, while the report counts the record.
    assert submission_map['layers']['alignment']['alignments'] == 0
    assert report['alignment']['identity']['excluding_indels'] == 1.0


def test_the_submission_map_draws_the_alignment_by_reference_chromosome_name(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    kwargs['reference_provenance'] = {'reference_contigs': [{'accession': 'chr1', 'name': 'I'}]}
    comparative.run_submission_comparison(**kwargs)
    submission_map = json.loads((tmp_path / 'out' / 'submission.cgview.json').read_text())
    [alignment] = [f for f in submission_map['cgview']['features'] if f['source'] == 'alignment']
    assert (alignment['name'], alignment['contig'], alignment['start'], alignment['stop']) == ('I', 'chr1', 1, 10_600)
    assert alignment['legend'] == 'Aligned ≥ 99%'
    [gene] = [f for f in submission_map['cgview']['features'] if f['source'] == 'transferred-gene']
    assert gene['name'] == 'GENE1' and gene['meta']['reference_locus']['contig'] == 'chr1'


def test_reference_scan_is_reused_by_the_next_comparison(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    comparative.run_submission_comparison(**kwargs)
    receipt = json.loads((tmp_path / 'out/run.receipt.json').read_text())
    assert receipt['reference_scan_reused'] is False
    comparative.run_submission_comparison(**kwargs, force_rebuild=True)
    receipt = json.loads((tmp_path / 'out/run.receipt.json').read_text())
    assert receipt['reference_scan_reused'] is True
    assert receipt['inputs']['reference']['value']


def test_completeness_runs_beside_the_alignment_and_reads_against_the_reference(tmp_path, monkeypatch, fake_compleasm):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    monkeypatch.setattr(comparative.settings, 'work_dir', tmp_path / 'work')
    comparative.run_submission_comparison(**kwargs)
    directory = tmp_path / 'out'
    report = json.loads((directory / 'assembly.report.json').read_text())
    completeness = report['completeness']
    assert completeness['status'] == 'completed'
    assert completeness['dataset'] == {'name': 'eukaryota_odb12', 'release': '2026-05-22'}
    assert completeness['upload']['complete']['percent'] == 85.27
    assert completeness['reference']['complete']['percent'] == 86.82
    assert 'busco_full_table.tsv' in report['downloads']
    receipt = json.loads((directory / 'run.receipt.json').read_text())
    stage = next(s for s in receipt['stages'] if s['name'] == 'completeness_assessment')
    assert stage['outcome'] == 'completed' and stage['parameters']['lineage'] == 'eukaryota'
    assert 'busco_full_table.tsv' in receipt['artifacts']
    assert receipt['software_versions']['compleasm'] == '0.2.9'
    assert not list((tmp_path / 'work').glob('completeness-*')), 'local scratch is removed'


def test_miniprot_runs_beside_the_alignment_and_stops_when_it_fails(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    runs = _fake_miniprot(monkeypatch, lambda gff: gff.write_text(""))
    comparative.run_submission_comparison(**kwargs)
    stage = next(s for s in json.loads((tmp_path / 'out/run.receipt.json').read_text())['stages']
                 if s['name'] == 'miniprot_alignment')
    assert stage['outcome'] == 'completed' and stage['parameters']['threads'] > 0
    assert stage['concurrent_wall_seconds'] == runs[0].wall_seconds

    seen = []
    def killed(**args):
        seen.append(len(runs))
        raise RuntimeError("minimap2 failed (rc=-9)")
    monkeypatch.setattr(comparative, "run_minimap2", killed)
    with pytest.raises(RuntimeError, match="rc=-9"):
        comparative.run_submission_comparison(**kwargs, force_rebuild=True)
    assert seen == [2], "miniprot was running before minimap2 started"
    assert runs[1].stopped and runs[1].waits == []


def _slow_completeness(tmp_path, monkeypatch, seconds):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    monkeypatch.setattr(comparative.settings, 'work_dir', tmp_path / 'work')
    monkeypatch.setenv('FAKE_COMPLEASM_SLEEP', str(seconds))
    return kwargs


def _completeness_record(directory):
    report = json.loads((directory / 'assembly.report.json').read_text())
    receipt = json.loads((directory / 'run.receipt.json').read_text())
    return report, receipt, next(s for s in receipt['stages'] if s['name'] == 'completeness_assessment')


def test_results_are_published_before_a_slow_completeness_which_fills_in_after(tmp_path, monkeypatch, fake_compleasm):
    from services.run_receipt import sha256_file
    kwargs = _slow_completeness(tmp_path, monkeypatch, 3)
    directory = tmp_path / 'out'
    seen = []
    def on_results(result):
        report, receipt, stage = _completeness_record(directory)
        seen.append({'cached': result.cached, 'completeness': report['completeness']['status'],
                     'table': 'busco_full_table.tsv' in report['downloads'],
                     'marker': (directory / 'comparison.metadata.json').is_file(),
                     'map': (directory / 'submission.cgview.json').is_file(),
                     'receipt': receipt['outcome'], 'stage': stage['outcome']})

    comparative.run_submission_comparison(**kwargs, on_results=on_results)

    assert seen == [{'cached': False, 'completeness': 'running', 'table': False, 'marker': True, 'map': True,
                     'receipt': 'completed', 'stage': 'running'}]
    report, receipt, stage = _completeness_record(directory)
    assert report['completeness']['status'] == 'completed'
    assert report['completeness']['upload']['complete']['percent'] == 85.27
    assert 'busco_full_table.tsv' in report['downloads']
    assert stage['outcome'] == 'completed' and stage['concurrent_wall_seconds'] >= 3
    for name in ('assembly.report.json', 'busco_full_table.tsv'):
        assert receipt['artifacts'][name]['sha256'] == sha256_file(directory / name)
    assert not list((tmp_path / 'work').glob('completeness-*'))
    # The finished result is a valid cache: nothing runs again.
    monkeypatch.setattr(comparative, 'run_minimap2', lambda **a: pytest.fail('cached'))
    assert comparative.run_submission_comparison(**kwargs).cached


def test_completeness_left_by_a_stopped_worker_runs_again_without_the_results(tmp_path, monkeypatch, fake_compleasm):
    kwargs = _slow_completeness(tmp_path, monkeypatch, 3)
    directory = tmp_path / 'out'
    finish = comparative._finish_completeness
    def sigterm(*args, **kw):
        raise SystemExit(0)  # what the worker's SIGTERM handler raises
    monkeypatch.setattr(comparative, '_finish_completeness', sigterm)
    with pytest.raises(SystemExit):
        comparative.run_submission_comparison(**kwargs)
    report, receipt, stage = _completeness_record(directory)
    assert report['completeness']['status'] == 'running' and stage['outcome'] == 'running'
    assert receipt['outcome'] == 'completed' and (directory / 'comparison.metadata.json').is_file()
    assert not list((tmp_path / 'work').glob('completeness-*')), 'compleasm stopped and its scratch removed'

    monkeypatch.setattr(comparative, '_finish_completeness', finish)
    monkeypatch.setenv('FAKE_COMPLEASM_SLEEP', '0')
    monkeypatch.setattr(comparative, 'run_minimap2', lambda **a: pytest.fail('the results are not made again'))
    published = []
    result = comparative.run_submission_comparison(**kwargs, on_results=published.append)
    assert result.cached and published == [result]
    report, receipt, stage = _completeness_record(directory)
    assert report['completeness']['status'] == 'completed' and stage['outcome'] == 'completed'
    assert comparative.run_submission_comparison(**kwargs).cached
    assert not list((tmp_path / 'work').glob('completeness-*'))


def test_a_completeness_that_cannot_be_recorded_leaves_the_results(tmp_path, monkeypatch, fake_compleasm):
    kwargs = _slow_completeness(tmp_path, monkeypatch, 3)
    directory = tmp_path / 'out'
    def broken(*args, **kw):
        raise OSError("No space left on device")
    monkeypatch.setattr(comparative, '_completeness_stage', broken)

    result = comparative.run_submission_comparison(**kwargs)

    assert result.cached is False and (directory / 'comparison.metadata.json').is_file()
    report, receipt, stage = _completeness_record(directory)
    assert receipt['outcome'] == 'completed'
    assert report['completeness']['status'] == 'failed' and stage['outcome'] == 'failed'
    assert report['completeness']['reason'] == 'Completeness could not be recorded: No space left on device'
    assert comparative.run_submission_comparison(**kwargs).cached, 'the record stays a valid result'


def test_the_reference_kingdom_chooses_the_marker_set(tmp_path, monkeypatch):
    from services.assembly_completeness import COMPLETENESS_POLICY
    from tests.fake_compleasm import install
    binary, library = install(tmp_path / 'tool', lineages=('eukaryota', 'metazoa'))
    monkeypatch.setenv('COMPLEASM_PATH', str(binary))
    monkeypatch.setenv('COMPLEASM_LIBRARY', str(library))
    monkeypatch.setitem(COMPLETENESS_POLICY, 'lineage', None)
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    kwargs['reference_provenance'] = {'taxonomy': {'kingdom': 'Metazoa', 'phylum': 'Chordata', 'class_name': 'Mammalia'}}
    monkeypatch.setattr(comparative.settings, 'work_dir', tmp_path / 'work')
    comparative.run_submission_comparison(**kwargs)
    report = json.loads((tmp_path / 'out' / 'assembly.report.json').read_text())
    assert report['completeness']['dataset']['name'] == 'metazoa_odb12'
    assert report['completeness']['lineage_basis'] == "Chosen from the reference's kingdom (Metazoa)."
    receipt = json.loads((tmp_path / 'out' / 'run.receipt.json').read_text())
    stage = next(s for s in receipt['stages'] if s['name'] == 'completeness_assessment')
    assert stage['parameters']['lineage'] == 'metazoa'
    assert receipt['reference']['taxonomy']['kingdom'] == 'Metazoa'


def test_without_compleasm_the_report_says_so_and_the_comparison_completes(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    comparative.run_submission_comparison(**kwargs)
    report = json.loads((tmp_path / 'out' / 'assembly.report.json').read_text())
    assert report['completeness']['status'] == 'unavailable'
    assert 'busco_full_table.tsv' not in report['downloads']
    receipt = json.loads((tmp_path / 'out' / 'run.receipt.json').read_text())
    assert next(s for s in receipt['stages'] if s['name'] == 'completeness_assessment')['outcome'] == 'unavailable'


def test_a_single_sequence_is_compared_with_the_reference_sequence_it_aligns_to(tmp_path, monkeypatch, fake_compleasm):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    monkeypatch.setattr(comparative.settings, 'work_dir', tmp_path / 'work')
    reference = dict(_read_fasta_records(Path(kwargs['reference_fasta_path'])))
    _write_fasta(Path(kwargs['upload_fasta_path']), {'chr1': reference['chr1']})
    with open(kwargs['reference_genes_path'], 'a') as genes:
        genes.write(json.dumps({"id": 3, "name": "GENE3", "contig": "chr2", "start": 4001, "stop": 4600,
                                "strand": 1, "cds": [[4001, 4600]], "product": "kinase 3"}) + "\n")
    comparative.run_submission_comparison(**kwargs)
    directory = tmp_path / 'out'
    report = json.loads((directory / 'assembly.report.json').read_text())
    assert report['scope']['kind'] == 'single_sequence'
    assert report['scope']['reference_sequences'] == ['chr1']
    # The reference side is chr1 alone: chr2 is neither unaligned nor a source of unsupported genes.
    assert [c['name'] for c in report['alignment']['reference']['contigs']] == ['chr1']
    assert report['alignment']['reference']['aligned_fraction'] == 1.0
    assert set(report['genes_by_reference_chromosome']) == {'chr1'}
    assert not any(line.startswith('reference\tchr2') for line in (directory / 'unaligned_regions.tsv').read_text().splitlines())
    assert any('One sequence was uploaded' in text for text in report['limitations'])
    assert report['completeness']['status'] == 'skipped'
    assert not (directory / 'busco_full_table.tsv').exists()
    summary = json.loads((directory / 'genes.json').read_text())['summary']
    assert summary['reference_genes'] == 1 and summary['unsupported_genes'] == 0
    assert summary['scope']['whole_reference_genes'] == 3 and summary['scope']['candidates_outside_scope'] == 0
    receipt = json.loads((directory / 'run.receipt.json').read_text())
    stage = next(s for s in receipt['stages'] if s['name'] == 'completeness_assessment')
    assert stage['outcome'] == 'skipped'
    assert not list((tmp_path / 'work').glob('completeness-*')), 'compleasm never started'


def test_the_contamination_screen_runs_beside_the_alignment(tmp_path, monkeypatch, fake_branchwater):
    from tests.fake_branchwater import write_signature
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    monkeypatch.setattr(comparative.settings, 'work_dir', tmp_path / 'work')
    upload = Path(kwargs['upload_fasta_path'])
    write_signature(Path(f"{upload}.sig"), dict(_read_fasta_records(upload)))
    # The reference's sketch is set aside; this upload is its reference, so nothing is left to screen.
    reference_signature = tmp_path / 'reference.sig'
    write_signature(reference_signature, dict(_read_fasta_records(Path(kwargs['reference_fasta_path']))))
    comparative.run_submission_comparison(**kwargs, reference_signature_path=str(reference_signature))
    directory = tmp_path / 'out'
    report = json.loads((directory / 'assembly.report.json').read_text())
    assert report['contamination']['status'] == 'completed' and report['contamination']['detected'] is False
    assert report['contamination']['reference_kmers_set_aside'] > 0
    assert 'contamination.tsv' in report['downloads']
    receipt = json.loads((directory / 'run.receipt.json').read_text())
    stage = next(s for s in receipt['stages'] if s['name'] == 'contamination_screen')
    assert stage['outcome'] == 'completed' and stage['parameters']['threshold_bp'] == 50_000
    assert 'contamination.tsv' in receipt['artifacts']
    assert not list((tmp_path / 'work').glob('contamination-*')), 'local scratch is removed'


def test_without_the_plugin_the_screen_is_unavailable_and_the_comparison_completes(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    comparative.run_submission_comparison(**kwargs)
    report = json.loads((tmp_path / 'out' / 'assembly.report.json').read_text())
    assert report['contamination']['status'] == 'unavailable'
    assert 'contamination.tsv' not in report['downloads']
    receipt = json.loads((tmp_path / 'out' / 'run.receipt.json').read_text())
    assert next(s for s in receipt['stages'] if s['name'] == 'contamination_screen')['outcome'] == 'unavailable'


def test_zero_alignments_preserve_raw_evidence_and_failure_receipt(tmp_path, monkeypatch):
    kwargs = _local_inputs(tmp_path)
    monkeypatch.setattr(comparative, 'have_minimap2', lambda: True)
    monkeypatch.setattr(comparative, '_progress', lambda *a, **k: None)
    monkeypatch.setattr(comparative, 'run_minimap2', lambda **a: a['output_paf'].touch())
    _fake_miniprot(monkeypatch, lambda gff: pytest.fail('Must not run protein-only silently'))
    with pytest.raises(ValueError, match='No assembly alignments'):
        comparative.run_submission_comparison(**kwargs)
    receipt = json.loads((tmp_path / 'out/run.receipt.json').read_text())
    assert receipt['outcome'] == 'failed'
    assert (tmp_path / 'out/alignment.paf').is_file()
    assert next(s for s in receipt['stages'] if s['name'] == 'miniprot_alignment')['outcome'] == 'not_run'
    assert not (tmp_path / 'out/comparison.metadata.json').exists()


def test_corrupt_export_invalidates_new_result_cache(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    kwargs['reference_proteins_path'] = None
    comparative.run_submission_comparison(**kwargs)
    assert comparative.run_submission_comparison(**kwargs).cached
    (tmp_path / 'out/candidate_genes.tsv').write_text('corrupted')
    monkeypatch.setattr(comparative, 'run_minimap2', lambda **a: (_ for _ in ()).throw(RuntimeError('rebuild attempted')))
    with pytest.raises(RuntimeError, match='rebuild attempted'):
        comparative.run_submission_comparison(**kwargs)
    assert not (tmp_path / 'out/assembly.report.json').exists()


def test_partial_protein_output_is_retained_on_tool_failure(tmp_path, monkeypatch):
    kwargs = _two_track_inputs(tmp_path)
    _stub_alignment(monkeypatch, tmp_path)
    def broken(gff):
        gff.write_text('##gff-version 3\n# partial evidence\n')
        raise RuntimeError('miniprot failed')
    _fake_miniprot(monkeypatch, broken)
    with pytest.raises(RuntimeError, match='miniprot failed'):
        comparative.run_submission_comparison(**kwargs)
    receipt = json.loads((tmp_path / 'out/run.receipt.json').read_text())
    protein = next(s for s in receipt['stages'] if s['name'] == 'miniprot_alignment')
    assert protein['outcome'] == 'failed'
    assert protein['parameters']['threads'] > 0
    assert (tmp_path / 'out/protein_alignment.gff3').read_text().endswith('# partial evidence\n')
    assert not (tmp_path / 'out/comparison.metadata.json').exists()
