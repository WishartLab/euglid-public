"""Helixer's predictions reconciled with the transferred genes
(services/helixer_merge.py, pipelines/helixer_merge.py): the same-strand span
rule, agreeing and differing evidence, opposite strands, reading frames under
the genetic code policy, the GFF3 and map outputs, and every way the inputs can
be missing or wrong."""
import json
from pathlib import Path

import pytest

from config import settings
from pipelines import helixer_merge as merge_pipeline
from schemas import HelixerMergeRequest
from services import helixer_merge as hm
from services.GFF3GeneStructures import iter_gene_structures
from services.submission_genes import reverse_complement
from services.submission_map import HELIXER_LEGEND, HELIXER_SOURCE, LAYER_FORMAT, helixer_layer

FILLER = "C"


def orf(codons: int, start="ATG", stop="TAA", middle="GCT") -> str:
    return start + middle * codons + stop


def place(sequence: list[str], at: int, piece: str):
    """Write ``piece`` into ``sequence`` (a list of bases) from 1-based ``at``."""
    sequence[at - 1:at - 1 + len(piece)] = list(piece)


def helixer_gene(gid, contig, strand, exons, cds):
    """Helixer's GFF3 rows for one gene: gene, mRNA, exons, UTRs, CDS."""
    rna = f"{gid}.1"
    start, stop = exons[0][0], exons[-1][1]
    rows = [(contig, "gene", start, stop, strand, f"ID={gid}"),
            (contig, "mRNA", start, stop, strand, f"ID={rna};Parent={gid}")]
    rows += [(contig, "exon", a, b, strand, f"ID={rna}.exon.{n};Parent={rna}") for n, (a, b) in enumerate(exons, 1)]
    rows += [(contig, "CDS", a, b, strand, f"ID={rna}.CDS.{n};Parent={rna}") for n, (a, b) in enumerate(cds, 1)]
    return "".join(f"{c}\tHelixer\t{k}\t{a}\t{b}\t.\t{s}\t{'0' if k == 'CDS' else '.'}\t{attrs}\n"
                   for c, k, a, b, s, attrs in rows)


def transferred(reference_id, contig, start, stop, strand, cds=None, table=1, name=None):
    gene = {"reference_id": reference_id, "name": name or f"G{reference_id}", "gene_id": str(1000 + reference_id),
            "product": f"product {reference_id}", "contig": contig, "start": start, "stop": stop, "strand": strand,
            "evidence": ["nucleotide"], "transl_table": table}
    gene["cds"] = {"status": "intact", "source": "reference_model", "segments": cds} if cds else {"status": "not_assessed"}
    return gene


@pytest.fixture
def upload(tmp_path, monkeypatch):
    return build_upload(tmp_path, monkeypatch)


def build_upload(tmp_path, monkeypatch):
    """A job's upload directory with an upload, genes.json, transferred_genes.gff3
    and Helixer's output, built so each prediction tests one rule. Also what
    spec/fixtures/helixer_seam/merge_response.json was recorded from."""
    monkeypatch.setattr(settings, "uploads_dir", tmp_path / "uploads")
    directory = tmp_path / "uploads" / "job_abc"
    directory.mkdir(parents=True)
    c1, c2, mt = [FILLER] * 6000, [FILLER] * 2000, [FILLER] * 1500

    # H1 agrees with T1 (same CDS), H2 differs from T2 (shares a few bases),
    # H3 is on the other strand from T3, H4 stands alone, H5 shares one base
    # with T4, H6 ends one base before T5, H7 overlaps T6 (no coding model).
    place(c1, 101, orf(30))                       # T1 / H1: 101-196
    place(c1, 1001, orf(30))                      # H2: 1001-1096, T2 coding 1090-1300
    place(c1, 2001, reverse_complement(orf(40)))  # H3 on minus: 2001-2126
    place(c1, 3001, orf(20, stop="TAG"))          # H4 alone, intact
    place(c1, 3501, orf(20))                      # H5: 3501-3566, T4 3566-3700
    place(c1, 4001, orf(10))                      # H6: 4001-4036, T5 4037-4200
    place(c1, 4501, orf(10))                      # H7 inside T6's span 4400-4600
    place(c1, 5001, orf(10, middle="GCT") .replace("GCTGCT", "GCTTGA", 1))  # H8: premature stop
    place(c2, 101, orf(10, start="CCC"))          # H9: missing start (CCC is no start in any table)
    place(c2, 301, "ATG" + "GCT" * 10)            # H10: no stop codon
    place(c2, 601, "ATG" + "GCT" * 10 + "G" + "TAA")  # H11: not a codon multiple
    place(c2, 901, "ATG" + "GNT" + "GCT" * 9 + "TAA")  # H12: ambiguous base
    # mt: transferred genes use table 4, where TGA is tryptophan.
    place(mt, 101, "ATG" + "GCT" * 5 + "TGA" + "GCT" * 5 + "TAA")  # H13 reads intact under table 4
    place(mt, 801, orf(30))                       # T7 (table 4)
    (directory / "genome.fasta").write_text(
        ">c1 first\n" + "".join(c1) + "\n>c2\n" + "".join(c2) + "\n>mt\n" + "".join(mt) + "\n")

    genes = [transferred(1, "c1", 101, 196, 1, cds=[[101, 196]]),
             transferred(2, "c1", 1050, 1300, 1, cds=[[1090, 1300]]),
             transferred(3, "c1", 1980, 2150, 1, cds=[[1990, 2140]]),
             transferred(4, "c1", 3566, 3700, 1, cds=[[3566, 3700]]),
             transferred(5, "c1", 4037, 4200, 1, cds=[[4037, 4200]]),
             transferred(6, "c1", 4400, 4600, 1),
             transferred(7, "mt", 801, 896, 1, cds=[[801, 896]], table=4)]
    ambiguous = [{"reference_id": 9, "name": "PARA", "placements": [
        {"contig": "c2", "start": 280, "stop": 360, "strand": 1, "evidence": "protein", "identity": 0.9},
        {"contig": "c1", "start": 5500, "stop": 5600, "strand": 1, "evidence": "protein", "identity": 0.9}]}]
    (directory / "genes.json").write_text(json.dumps({
        "format": "submission-genes-v3", "reference_accession": "GCF_000146045.2",
        "contigs": [{"name": "c1", "length": 6000}, {"name": "c2", "length": 2000}, {"name": "mt", "length": 1500}],
        "genes": genes, "ambiguous": ambiguous}))
    (directory / "transferred_genes.gff3").write_text(
        "##gff-version 3\n# transferred\n##sequence-region c1 1 6000\n"
        "c1\tEUGLID\tgene\t101\t196\t.\t+\t.\tID=candidate_1;Name=G1\n")
    (directory / "comparison.metadata.json").write_text("{}")

    gff = "##gff-version 3.2.1\n##species job_abc\n# " + "0" * 32 + "  /models/fungi.h5\n"
    gff += helixer_gene("job_abc_c1_000001", "c1", "+", [[90, 220]], [[101, 196]])
    gff += helixer_gene("job_abc_c1_000002", "c1", "+", [[1001, 1096]], [[1001, 1096]])
    gff += helixer_gene("job_abc_c1_000003", "c1", "-", [[2001, 2126]], [[2001, 2126]])
    gff += helixer_gene("job_abc_c1_000004", "c1", "+", [[2990, 3070]], [[3001, 3066]])
    gff += helixer_gene("job_abc_c1_000005", "c1", "+", [[3501, 3566]], [[3501, 3566]])
    gff += helixer_gene("job_abc_c1_000006", "c1", "+", [[4001, 4036]], [[4001, 4036]])
    gff += helixer_gene("job_abc_c1_000007", "c1", "+", [[4501, 4536]], [[4501, 4536]])
    gff += helixer_gene("job_abc_c1_000008", "c1", "+", [[5001, 5036]], [[5001, 5036]])
    # Two exons, the second on the other side of an intron of filler.
    gff += helixer_gene("job_abc_c1_000009", "c1", "+", [[5500, 5520], [5560, 5590]], [[5501, 5520], [5560, 5590]])
    gff += helixer_gene("job_abc_c2_000001", "c2", "+", [[101, 136]], [[101, 136]])
    gff += helixer_gene("job_abc_c2_000002", "c2", "+", [[301, 333]], [[301, 333]])
    gff += helixer_gene("job_abc_c2_000003", "c2", "+", [[601, 637]], [[601, 637]])
    gff += helixer_gene("job_abc_c2_000004", "c2", "+", [[901, 936]], [[901, 936]])
    gff += helixer_gene("job_abc_mt_000001", "mt", "+", [[101, 139]], [[101, 139]])
    # A gene Helixer wrote without a coding model: not counted.
    gff += "c2\tHelixer\tgene\t1500\t1600\t.\t+\t.\tID=job_abc_c2_000005\n"
    gff += "c2\tHelixer\tmRNA\t1500\t1600\t.\t+\t.\tID=job_abc_c2_000005.1;Parent=job_abc_c2_000005\n"
    gff += "c2\tHelixer\texon\t1500\t1600\t.\t+\t.\tID=job_abc_c2_000005.1.exon.1;Parent=job_abc_c2_000005.1\n"
    (directory / "helixer.gff3").write_text(gff)
    (directory / "helixer.run.json").write_text(json.dumps({"format": "helixer-run-v1", "wall_seconds": 12.5,
                                                            "model": {"lineage": "fungi"}}))
    return directory


def _merge(directory):
    return hm.merge(directory, job_id="job_abc", upload_fasta=directory / "genome.fasta",
                    raw_gff3=directory / "helixer.gff3", run={"format": "helixer-run-v1"}, map_layer=helixer_layer)


def _added(directory):
    return {gene["id"]: gene for gene in json.loads((directory / "helixer.json").read_text())["genes"]}


def test_same_strand_overlap_sets_a_prediction_aside_and_records_it_on_the_transferred_gene(upload):
    summary = _merge(upload)
    data = json.loads((upload / "helixer.json").read_text())
    added = _added(upload)
    evidence = {record["reference_id"]: record for record in data["evidence"]}

    # H1's CDS is T1's: set aside, agrees.
    assert "job_abc_c1_000001" not in added
    assert evidence[1]["status"] == "agrees"
    assert evidence[1]["predictions"][0] == {
        "helixer_id": "job_abc_c1_000001", "contig": "c1", "start": 90, "stop": 220, "strand": 1,
        "status": "agrees", "shared_coding_bases": 96, "fraction_of_shorter": 1.0, "compared": "coding models"}
    # H2 shares 7 coding bases with T2, well under half of the shorter: differs.
    assert "job_abc_c1_000002" not in added
    assert evidence[2]["status"] == "differs"
    assert evidence[2]["predictions"][0]["shared_coding_bases"] == 7
    # H5 shares exactly one base (3566) with T4's span: touching, set aside.
    assert "job_abc_c1_000005" not in added
    assert evidence[4]["predictions"][0]["shared_coding_bases"] == 1
    assert evidence[4]["status"] == "differs"
    # H7 lies inside T6, which has no coding model: compared with its span.
    assert "job_abc_c1_000007" not in added
    assert evidence[6]["predictions"][0]["compared"] == "coding model against the transferred gene's span"
    assert evidence[6]["status"] == "agrees"

    assert summary["predicted_genes"] == 14
    assert summary["non_coding_genes_ignored"] == 1
    assert summary["set_aside"] == 4
    assert (summary["set_aside_agrees"], summary["set_aside_differs"]) == (2, 2)
    assert (summary["transferred_genes_agreeing"], summary["transferred_genes_differing"]) == (2, 2)
    assert summary["added"] == 10
    assert summary["transferred_genes"] == 7


def test_opposite_strand_and_adjacent_predictions_are_added(upload):
    _merge(upload)
    added = _added(upload)
    # H3 overlaps T3 but on the other strand: kept, and says so.
    assert added["job_abc_c1_000003"]["strand"] == -1
    assert added["job_abc_c1_000003"]["opposite_strand_of"] == [{"reference_id": 3, "name": "G3"}]
    # H6 ends one base before T5 begins: no shared base, added.
    assert "job_abc_c1_000006" in added
    assert "opposite_strand_of" not in added["job_abc_c1_000006"]
    assert "job_abc_c1_000004" in added


def test_added_genes_keep_helixers_ids_and_take_nothing_of_a_reference_gene(upload):
    _merge(upload)
    gene = _added(upload)["job_abc_c1_000004"]
    assert gene["transcript_id"] == "job_abc_c1_000004.1"
    assert gene["evidence"] == ["helixer"]
    for field in ("name", "product", "gene_id", "reference_id", "protein_accession", "uniprot_accession"):
        assert field not in gene
    # Its span is Helixer's gene row, UTRs included; its CDS Helixer's.
    assert (gene["start"], gene["stop"]) == (2990, 3070)
    assert gene["cds"]["segments"] == [[3001, 3066]]


def test_a_prediction_at_a_several_loci_genes_candidate_locus_is_added_and_names_it(upload):
    _merge(upload)
    added = _added(upload)
    assert added["job_abc_c1_000009"]["candidate_locus_of"] == [{"reference_id": 9, "name": "PARA"}]
    # PARA's other candidate locus overlaps H10.
    assert added["job_abc_c2_000002"]["candidate_locus_of"] == [{"reference_id": 9, "name": "PARA"}]


def test_reading_frames_are_read_off_the_upload_under_the_sequences_genetic_code(upload):
    summary = _merge(upload)
    added = _added(upload)
    status = {gid: gene["cds"]["status"] for gid, gene in added.items()}
    assert status["job_abc_c1_000004"] == "intact"
    assert status["job_abc_c1_000003"] == "intact"  # minus strand, read reverse-complemented
    assert status["job_abc_c1_000008"] == "premature_stop"
    assert status["job_abc_c2_000001"] == "missing_start"
    assert status["job_abc_c2_000002"] == "missing_stop"
    assert status["job_abc_c2_000003"] == "frameshift"
    assert status["job_abc_c2_000004"] == "sequence_uncertain"
    # mt's transferred genes record table 4, where TGA codes tryptophan.
    assert status["job_abc_mt_000001"] == "intact"
    assert added["job_abc_mt_000001"]["cds"]["translation_table"] == 4
    assert added["job_abc_c1_000004"]["cds"]["translation_table"] == 1
    assert added["job_abc_c1_000004"]["cds"]["protein_length"] == 21
    data = json.loads((upload / "helixer.json").read_text())
    assert data["genetic_code"]["upload_default"] == 1
    assert data["genetic_code"]["by_sequence"] == {"mt": 4}
    # Intact: H4, H3, H6 and the mitochondrial H13.
    assert summary["cds_status"]["intact"] == 4


def test_two_exon_prediction_is_read_across_its_intron(upload):
    _merge(upload)
    gene = _added(upload)["job_abc_c1_000009"]
    assert gene["cds"]["segments"] == [[5501, 5520], [5560, 5590]]
    assert gene["cds"]["length"] == 51
    assert gene["exons"] == [[5500, 5520], [5560, 5590]]


def test_gene_model_gff3_holds_the_transferred_genes_then_helixers_with_its_source(upload):
    _merge(upload)
    lines = (upload / "gene_models.gff3").read_text().splitlines()
    assert lines[0] == "##gff-version 3"
    assert "##sequence-region c1 1 6000" in lines and "##sequence-region mt 1 1500" in lines
    rows = [line.split("\t") for line in lines if not line.startswith("#")]
    assert rows[0][1:3] == ["EUGLID", "gene"] and rows[0][8] == "ID=candidate_1;Name=G1"
    helixer_rows = [row for row in rows if row[1] == "Helixer"]
    assert {row[1] for row in rows} == {"EUGLID", "Helixer"}
    genes = [row for row in helixer_rows if row[2] == "gene"]
    assert len(genes) == 10
    first = next(row for row in genes if "ID=job_abc_c1_000004;" in row[8])
    assert (first[3], first[4], first[6]) == ("2990", "3070", "+")
    assert "Name=" not in first[8] and "product=" not in first[8]
    assert "valid_ORF=true" in first[8] and "evidence=helixer" in first[8]
    two_exon = [row for row in helixer_rows if "job_abc_c1_000009.1" in row[8]]
    assert [row[2] for row in two_exon] == ["mRNA", "exon", "exon", "five_prime_UTR", "CDS", "CDS"]
    assert [row[7] for row in two_exon if row[2] == "CDS"] == ["0", "1"]
    # It reads back as gene models: every added gene with its CDS.
    loci = []
    records = list(iter_gene_structures(str(upload / "gene_models.gff3"), gene_cb=loci.append))
    coding = {rec["gene_gff_id"] for rec, _ in records if rec["cds"]}
    assert {gid for gid in _added(upload)} <= coding


def test_map_layer_is_a_track_of_its_own(upload):
    _merge(upload)
    layer = json.loads((upload / "helixer.cgview.json").read_text())
    assert layer["format"] == LAYER_FORMAT and layer["count"] == 10
    assert layer["track"]["dataKeys"] == HELIXER_SOURCE
    assert layer["legend"] == [{"name": HELIXER_LEGEND, "swatchColor": "rgba(219,39,119,1)"}]
    feature = next(f for f in layer["features"] if f["name"] == "job_abc_c1_000009")
    assert feature["source"] == HELIXER_SOURCE and feature["legend"] == HELIXER_LEGEND
    assert feature["locations"] == [[5501, 5520], [5560, 5590]]
    assert feature["meta"]["kind"] == "helixer_gene" and feature["meta"]["candidate_locus_of"] == ["PARA"]
    minus = next(f for f in layer["features"] if f["name"] == "job_abc_c1_000003")
    assert minus["strand"] == -1 and minus["meta"]["opposite_strand_of"] == ["G3"]
    # What Helixer says at each transferred gene's locus, for its card.
    assert layer["evidence"]["1"] == {"status": "agrees", "predictions": ["job_abc_c1_000001"]}
    assert layer["evidence"]["2"] == {"status": "differs", "predictions": ["job_abc_c1_000002"]}
    assert set(layer["evidence"]) == {"1", "2", "4", "6"}


def test_merging_again_writes_the_same_results(upload):
    _merge(upload)
    first = json.loads((upload / "helixer.json").read_text())
    gff = (upload / "gene_models.gff3").read_text()
    layer = (upload / "helixer.cgview.json").read_text()
    _merge(upload)
    again = json.loads((upload / "helixer.json").read_text())
    first.pop("merged_at"), again.pop("merged_at")
    assert again == first
    assert (upload / "gene_models.gff3").read_text() == gff
    assert (upload / "helixer.cgview.json").read_text() == layer


def test_an_empty_prediction_is_a_valid_result(upload):
    (upload / "helixer.gff3").write_text("##gff-version 3.2.1\n##species job_abc\n")
    summary = _merge(upload)
    assert summary["predicted_genes"] == 0 and summary["added"] == 0
    assert json.loads((upload / "helixer.cgview.json").read_text())["features"] == []


@pytest.mark.parametrize("row, message", [
    ("chrUn\tHelixer\tgene\t1\t50\t.\t+\t.\tID=x1\n", "not an uploaded sequence"),
    ("c1\tHelixer\tgene\t5990\t6010\t.\t+\t.\tID=x1\n", "outside c1"),
    ("c1\tHelixer\tgene\t10\t50\t.\t.\t.\tID=x1\n", "no strand"),
    ("c1\tHelixer\tgene\t10\t50\n", "columns"),
    ("c1\tHelixer\tgene\t10\t50\t.\t+\t.\tID=job_abc_c1_000004\n", "appears twice"),
    ("c1\tHelixer\tgene\t10\t50\t.\t+\t.\tID=candidate_3\n", "transferred gene"),
    ("c1\tHelixer\tCDS\t10\t50\t.\t+\t0\tParent=nowhere\n", "without a parent"),
])
def test_unreadable_output_is_refused_with_the_reason(upload, row, message):
    with (upload / "helixer.gff3").open("a") as handle:
        handle.write(row)
    with pytest.raises(hm.MalformedOutput, match=message):
        _merge(upload)
    assert not (upload / "helixer.json").exists()


def test_an_upload_that_no_longer_matches_the_comparison_fails(upload):
    (upload / "genome.fasta").write_text(">c1\nACGT\n>c2\nACGT\n>mt\nACGT\n")
    with pytest.raises(ValueError, match="not the 6000 bp compared"):
        _merge(upload)


def _request(directory, **overrides):
    return HelixerMergeRequest(**{"job_id": "job_abc", "upload_dir": str(directory),
                                  "upload_fasta_path": str(directory / "genome.fasta"), **overrides})


def test_the_endpoint_merges_and_lists_what_it_wrote(upload):
    result = merge_pipeline.run(_request(upload))
    assert result.success, result.error
    assert result.summary["added"] == 10
    assert result.run["wall_seconds"] == 12.5
    assert set(result.artifacts) == {"helixer.gff3", "helixer.run.json", "helixer.json", "helixer.cgview.json",
                                     "gene_models.gff3"}


@pytest.mark.parametrize("prepare, kind, message", [
    (lambda d: (d / "helixer.run.json").unlink(), "missing", "helixer.run.json is missing"),
    (lambda d: (d / "genome.fasta").unlink(), "missing", "no longer on disk"),
    (lambda d: (d / "comparison.metadata.json").unlink(), "missing", "has not published"),
    (lambda d: (d / "genes.json").unlink(), "missing", "genes.json is missing"),
    (lambda d: (d / "helixer.gff3").unlink(), "missing", "GFF3 is missing"),
    (lambda d: (d / "helixer.gff3").write_text("##gff-version 3\nc9\tH\tgene\t1\t2\t.\t+\t.\tID=a\n"),
     "malformed_output", "could not be read"),
])
def test_the_endpoint_says_what_was_missing_or_wrong(upload, prepare, kind, message):
    prepare(upload)
    result = merge_pipeline.run(_request(upload))
    assert not result.success
    assert result.error_kind == kind
    assert message in result.error


def test_the_endpoint_refuses_a_directory_outside_shared_storage_or_another_jobs(upload, tmp_path):
    elsewhere = tmp_path / "elsewhere" / "job_abc"
    elsewhere.mkdir(parents=True)
    assert "not under shared data storage" in merge_pipeline.run(_request(elsewhere)).error
    assert "not the upload directory" in merge_pipeline.run(_request(upload, job_id="job_other")).error
    result = merge_pipeline.run(_request(upload, upload_fasta_path=str(tmp_path / "genome.fasta")))
    assert "not inside the job's upload directory" in result.error
