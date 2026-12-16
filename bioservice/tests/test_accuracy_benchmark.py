"""Software checks for the scorer; these synthetic inputs are not validation data."""
import json
import pytest

from benchmarks.accuracy import annotation, eligible, read_as_genes, reference_contigs, top_hits, match_loci, score_annotation, load_manifest


def gene(start, stop, **kwargs):
    return {"contig": "chr1", "strand": 1, "start": start, "stop": stop, **kwargs}


def test_exclusion_removes_paired_assembly_and_taxonomic_rank():
    query = {"accession": "GCA_1.1", "paired_accession": "GCF_1.1", "taxonomy": {"species": 1, "genus": 2, "family": 3}}
    same = {"accession": "GCF_2.1", "taxonomy": query["taxonomy"]}
    other = {"accession": "GCF_3.1", "taxonomy": {"species": 4, "genus": 5, "family": 6}}
    paired = {**same, "accession": "GCF_1.1"}
    assert eligible(query, [same, other, paired], "assembly") == [same, other]
    assert eligible(query, [same, other, paired], "species") == [other]


def test_top_hits_include_score_and_truth_ties_but_not_unaligned_truth():
    assert top_hits({"a": .8, "b": .8}, {"a": .7, "b": .9}, 1) == 1
    assert top_hits({"a": .8, "b": .7}, {"a": .9, "b": .9}, 1) == 1
    assert top_hits({"a": .8, "b": .7}, {"a": .7, "b": .9}, 1) == 0
    assert top_hits({"a": .8}, {"a": 0}, 5) is None
    assert top_hits({}, {}, 1) is None
    assert top_hits({"a": 0}, {"a": .9}, 1) is None


def test_matching_reassigns_overlapping_loci_and_does_not_count_duplicates():
    truth = [gene(1, 100), gene(51, 150)]
    predicted = [gene(26, 125), gene(1, 100), gene(1, 100, strand=-1)]
    assert match_loci(predicted, truth) == [(0, 1), (1, 0)]
    assert len(match_loci([gene(1, 100), gene(1, 100)], truth[:1])) == 1


def test_scores_wrong_cds_boundaries_frames_and_protein_gaps():
    truth = [gene(1, 12, cds=[[1, 12]], exons=[[1, 12]], protein_accession="P1", phases=[0])]
    predicted = [gene(1, 12, cds=[[1, 9]], frame_status="missing_stop")]
    scores = score_annotation(predicted, truth, {"chr1": "ATGAAACCCTAA"}, {"P1": "MKP"}, has_exons=False)
    assert scores["gene_recall"] == 1
    assert scores["cds_recall"] == 0
    assert scores["exons_recall"] is None
    assert scores["protein_identity"] == 1
    assert scores["frame_agreement"] == 0
    assert scores["protein_pairs"] == scores["frame_pairs"] == 1


def test_manifest_rejects_changed_input_before_running_tools(tmp_path):
    path = tmp_path / "manifest.json"
    fasta = tmp_path / "genome.fna"
    fasta.write_text(">chr1\nATGC\n")
    path.write_text(json.dumps({"schema_version": 1, "kind": "pilot", "assemblies": [{
        "accession": "GCF_000000001.1", "role": "query", "source_url": "https://www.ncbi.nlm.nih.gov/",
        "annotation_release": "none", "taxonomy": {"species": "1", "genus": "2", "family": "3"},
        "files": {"fasta": {"path": "genome.fna", "sha256": "0" * 64}}}]}))
    with pytest.raises(ValueError, match="checksum differs"):
        load_manifest(path)


def test_a_complete_cds_flagged_partial_is_scored_and_a_truncated_one_is_not():
    # NCBI flags UTR-less mRNAs partial although their CDS is complete; transfer
    # tools copy the flag. Completeness is read from the sequence instead.
    sequences = {"chr1": "ATGAAACCCTAAGGGAAACCCTAA"}
    truth = [gene(1, 12, cds=[[1, 12]], protein_accession="P1", phases=[0], partial=True),
             gene(13, 24, cds=[[13, 24]], protein_accession="P2", phases=[0])]
    predicted = [gene(1, 12, cds=[[1, 12]], partial=True), gene(13, 24, cds=[[13, 24]])]
    scores = score_annotation(predicted, truth, sequences, {"P1": "MKP", "P2": "GKP"}, has_exons=False)
    # The second truth model has no start codon: truncated, so left out.
    assert scores["protein_pairs"] == scores["frame_pairs"] == 1
    assert scores["protein_identity"] == scores["frame_agreement"] == 1


GFF = """##gff-version 3
chr1\tsrc\tgene\t1\t12\t.\t+\t.\tID=gene-a;Name=a
chr1\tsrc\tmRNA\t1\t12\t.\t+\t.\tID=rna-a;Parent=gene-a
chr1\tsrc\texon\t1\t12\t.\t+\t.\tID=exon-a;Parent=rna-a
chr1\tsrc\tCDS\t1\t12\t.\t+\t0\tID=cds-a;Parent=rna-a;protein_id=P1
chr1\tsrc\texon\t20\t30\t.\t+\t.\tID=stray;Parent=rna-missing
"""


def test_a_reference_annotation_records_rows_a_truth_annotation_rejects(tmp_path):
    path = tmp_path / "genomic.gff"
    path.write_text(GFF)
    with pytest.raises(ValueError, match="cannot be scored reliably"):
        annotation(path)
    problems = []
    loci = annotation(path, problems)
    assert [locus["name"] for locus in loci] == ["a"]
    assert problems and "1 exon/CDS rows" in problems[0]


GENELESS = """##gff-version 3
chrM\tsrc\ttRNA\t1\t65\t.\t+\t.\tID=rna-chrM:1..65;gbkey=tRNA;product=tRNA-Ile
chrM\tsrc\texon\t1\t65\t.\t+\t.\tID=exon-1;Parent=rna-chrM:1..65
chrM\tsrc\tmRNA\t100\t399\t.\t+\t.\tID=gene-cox2;Name=cox2;gbkey=Gene
chrM\tsrc\tCDS\t100\t399\t.\t+\t0\tID=cds-cox2;Parent=gene-cox2
chrM\tsrc\tregulatory_region\t500\t520\t.\t+\t.\tID=id-1
"""


def test_parentless_transcripts_holding_parts_are_read_as_genes_in_truth_and_tool_output(tmp_path):
    path = tmp_path / "genomic.gff"
    path.write_text(GENELESS)
    with pytest.raises(ValueError, match="cannot be scored reliably"):
        annotation(path)
    notes = []
    loci = read_as_genes(path, notes)
    assert [(locus["contig"], locus["start"], locus["stop"], bool(locus["cds"])) for locus in loci] == [
        ("chrM", 1, 65, False), ("chrM", 100, 399, True)]
    assert notes == ["2 parentless transcript rows holding exons or CDS (organellar genes written without a gene row) "
                     "were read as the genes they name."]
    path.write_text(GENELESS + "chrM\tsrc\texon\t600\t700\t.\t+\t.\tID=exon-9;Parent=rna-missing\n")
    with pytest.raises(ValueError, match="cannot be scored reliably"):
        read_as_genes(path, [])


TRANS_SPLICED = """##gff-version 3
chrM\tsrc\tgene\t100\t130\t.\t+\t.\tID=gene-nad1;Name=nad1;exception=trans-splicing
chrM\tsrc\tmRNA\t10\t130\t.\t+\t.\tID=rna-nad1;Parent=gene-nad1
chrM\tsrc\texon\t10\t21\t.\t+\t.\tID=exon-1;Parent=rna-nad1
chrM\tsrc\texon\t100\t130\t.\t+\t.\tID=exon-2;Parent=rna-nad1
chrM\tsrc\tCDS\t10\t21\t.\t+\t0\tID=cds-nad1;Parent=rna-nad1
chrM\tsrc\tCDS\t100\t130\t.\t+\t0\tID=cds-nad1;Parent=rna-nad1
"""


def test_reference_loci_span_every_piece_of_a_trans_spliced_gene_as_rails_exports_them(tmp_path):
    path = tmp_path / "genomic.gff"
    path.write_text(TRANS_SPLICED)
    gene_span, = annotation(path)
    exported, = annotation(path, export=True)
    assert (gene_span["start"], gene_span["stop"]) == (100, 130)
    assert (exported["start"], exported["stop"]) == (10, 130)
    assert all(exported["start"] <= lo <= hi <= exported["stop"] for lo, hi in exported["cds"])


def test_reference_contigs_name_organelle_genomes_from_region_rows(tmp_path):
    path = tmp_path / "genomic.gff"
    path.write_text("##gff-version 3\n"
                    "NC_1\tRefSeq\tregion\t1\t100\t.\t+\t.\tID=NC_1:1..100;chromosome=1;genome=chromosome\n"
                    "NC_2\tRefSeq\tregion\t1\t50\t.\t+\t.\tID=NC_2:1..50;Is_circular=true;genome=mitochondrion\n"
                    "NC_2\tRefSeq\tregion\t1\t50\t.\t+\t.\tID=again;genome=chromosome\n"
                    "NC_3\tRefSeq\tregion\t1\t40\t.\t+\t.\tID=NC_3:1..40;Is_circular=true;genome=chloroplast\n")
    assert reference_contigs(path) == [{"accession": "NC_1", "molecule_type": "Chromosome"},
                                       {"accession": "NC_2", "molecule_type": "Mitochondrion"},
                                       {"accession": "NC_3", "molecule_type": "Chloroplast"}]


LADDER_PAIR = {"ladder": "L", "query": "Q", "reference": "R", "left_out": "genus"}


def test_a_pair_that_cannot_be_measured_fails_its_methods_and_the_ladder_goes_on(capsys):
    # One unreadable pair must not discard the pairs a ladder has already measured.
    from benchmarks.accuracy import measure_pair

    def unreadable():
        raise ValueError("Annotation cannot be scored reliably: orphan_parts=1")
    rows = measure_pair(LADDER_PAIR, ["EUGLID", "liftoff"], unreadable)
    assert [(r["method"], r["status"], r["ladder"], r["left_out"]) for r in rows] == [
        ("EUGLID", "failed", "L", "genus"), ("liftoff", "failed", "L", "genus")]
    assert all(r["reason"] == "pair could not be measured: ValueError: Annotation cannot be scored reliably: "
               "orphan_parts=1" for r in rows)
    assert "Traceback" in capsys.readouterr().err
    assert measure_pair(LADDER_PAIR, ["EUGLID"], lambda: [{"method": "EUGLID", "status": "completed"}]) == [
        {"method": "EUGLID", "status": "completed"}]


PAIR_GFF = """##gff-version 3
chr1\tsrc\tgene\t1\t12\t.\t+\t.\tID=gene-a;Name=a
chr1\tsrc\tmRNA\t1\t12\t.\t+\t.\tID=rna-a;Parent=gene-a
chr1\tsrc\texon\t1\t12\t.\t+\t.\tID=exon-a;Parent=rna-a
chr1\tsrc\tCDS\t1\t12\t.\t+\t0\tID=cds-a;Parent=rna-a;protein_id=P1
"""

BROKEN_LIFTOFF = """#!/bin/sh
while [ $# -gt 0 ]; do [ "$1" = "-o" ] && out=$2; shift; done
printf 'chr1\\tLiftoff\\texon\\t1\\t12\\t.\\t+\\t.\\tID=x;Parent=rna-missing\\n' > "$out"
"""


@pytest.mark.parametrize("euglid_output", ["refused", "unreadable"])
def test_output_that_cannot_be_scored_fails_only_its_method(tmp_path, monkeypatch, euglid_output):
    from benchmarks import accuracy
    from pipelines import comparative
    files = {}
    for accession in ("Q", "R"):
        directory = tmp_path / accession
        directory.mkdir()
        (directory / "genome.fna").write_text(">chr1\nATGAAACCCTAA\n")
        (directory / "genomic.gff").write_text(PAIR_GFF)
        (directory / "protein.faa").write_text(">P1\nMKP\n")
        files[accession] = {"fasta": directory / "genome.fna", "gff": directory / "genomic.gff",
                            "proteins": directory / "protein.faa"}
    tools = tmp_path / "bin"
    tools.mkdir()
    (tools / "liftoff").write_text(BROKEN_LIFTOFF)
    (tools / "liftoff").chmod(0o755)
    monkeypatch.setenv("PATH", str(tools))
    monkeypatch.delenv("BENCHMARK_HEAVY_LOCK", raising=False)

    def comparison(*, out_dir, **_):
        if euglid_output == "refused":
            raise RuntimeError(accuracy.EUGLID_REFUSAL + "; the selected reference cannot support this upload")
        (tmp_path / out_dir / "genes.json").write_text("{not json")
    monkeypatch.setattr(comparative, "run_submission_comparison", comparison)
    # transfer() silences the pipeline's progress reports; restore them for later tests.
    monkeypatch.setattr(comparative, "_progress", comparative._progress)
    out = tmp_path / "out"
    out.mkdir()
    rows = accuracy.transfer({"accession": "Q"}, {"accession": "R"}, files, out,
                             {"R": {"alignment_identity": 0.9, "aligned_fraction": 0.9}}, 1,
                             baselines={"liftoff", "lifton"}, record_failures=True)
    by_method = {row["method"]: row for row in rows}
    assert by_method["EUGLID"]["status"] == ("refused" if euglid_output == "refused" else "failed")
    if euglid_output == "unreadable":
        assert by_method["EUGLID"]["reason"].startswith("output could not be scored: JSONDecodeError")
    assert by_method["liftoff"]["status"] == "failed"
    assert by_method["liftoff"]["reason"].startswith("output could not be scored: ValueError: Annotation cannot be "
                                                     "scored reliably")
    assert by_method["lifton"]["status"] == "unavailable"
