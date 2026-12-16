import gzip
import json
import subprocess

import pytest

from services.assembly_report import (
    aligned_runs, alignment_metrics, gene_outcomes, organellar_sequences, region_readers,
    single_sequence_scope, unaligned_rows, write_exports,
)
from services.submission_genes import assess_cds
from pathlib import Path

import services.assembly_scan as assembly_scan
from services.assembly_scan import cached_reference_scan, scan_assembly
from services.run_receipt import RunReceipt
from tools.minimap2 import parse_paf_lines


ROWS = ["q\t30\t0\t12\t+\tr\t30\t0\t12\t8\t14\t60\tcg:Z:4=2I2X2D4=\ttp:A:P",
        "q\t30\t0\t12\t+\tr\t30\t0\t12\t8\t14\t60\tcg:Z:4=2I2X2D4=\ttp:A:P",
        "q\t30\t20\t25\t-\tr\t30\t20\t25\t5\t5\t60\tcg:Z:5=\ttp:A:P"]


def test_full_resolution_unions_exclude_gaps_duplicates_and_include_reverse():
    result, regions = alignment_metrics(list(parse_paf_lines(ROWS)), {"q": 30, "orphan": 10}, {"r": 30},
                                        min_listed=1)
    assert result["upload"]["aligned_bases"] == 15
    assert result["upload"]["aligned_fraction"] == 15 / 40
    assert result["reference"]["aligned_fraction"] == 0.5
    assert regions["upload"] == [("q", 4, 6), ("q", 12, 20), ("q", 25, 30), ("orphan", 0, 10)]
    assert regions["reference"] == [("r", 6, 8), ("r", 12, 20), ("r", 25, 30)]
    first = result["upload"]["contigs"][0]
    assert (first["unaligned_bases"], first["unaligned_gaps"], first["listed_unaligned_regions"]) == (15, 3, 3)
    assert result["identity"]["weighted_mean"] == 21 / 33
    assert sum(b["count"] for b in result["identity"]["distribution"]) == 3
    assert {c["orientation"] for c in result["correspondence"]} == {"+", "-"}


def test_identity_is_split_into_its_columns_so_indels_can_be_left_out():
    # Two records of 4=2I2X2D4= and one of 5=: 33 columns, of which 4 inserted
    # and 4 deleted bases in two events each. Without them, identity is what a
    # k-mer ANI estimates: matching over matching plus mismatched bases.
    result, _ = alignment_metrics(list(parse_paf_lines(ROWS)), {"q": 30}, {"r": 30})
    identity = result["identity"]
    assert identity["columns"] == {"matching": 21, "mismatched": 4, "inserted": 4, "deleted": 4,
                                   "insertions": 2, "deletions": 2}
    assert sum(identity["columns"][k] for k in ("matching", "mismatched", "inserted", "deleted")) == 33
    assert identity["excluding_indels"] == 21 / 25
    assert "left out" in identity["excluding_indels_definition"]


def test_a_single_sequence_is_scoped_to_the_reference_sequences_taking_a_tenth_of_its_span():
    def row(target, start, end):
        return f"q\t1000\t{start}\t{end}\t+\t{target}\t1000\t{start}\t{end}\t{end - start}\t{end - start}\t60\tcg:Z:{end - start}=\ttp:A:P"
    records = list(parse_paf_lines([row("chrA", 0, 880), row("chrB", 880, 980), row("chrC", 980, 1000)]))
    assert single_sequence_scope(records) == ["chrA", "chrB"]  # chrC takes 2% of the span
    assert single_sequence_scope(records, min_share=0.95) == ["chrA"]  # none qualifies: the largest
    assert single_sequence_scope([]) == []
    result, regions = alignment_metrics(records, {"q": 1000}, {"chrA": 1000, "chrB": 1000, "chrC": 1000},
                                        min_listed=1, reference_scope=["chrA"])
    assert [c["name"] for c in result["reference"]["contigs"]] == ["chrA"]
    assert {name for name, _start, _end in regions["reference"]} == {"chrA"}
    assert len(result["correspondence"]) == 3  # every alignment still shown


def test_short_gaps_are_counted_but_only_long_ones_listed():
    result, regions = alignment_metrics(list(parse_paf_lines(ROWS)), {"q": 30, "orphan": 10}, {"r": 30},
                                        min_listed=8)
    assert regions["upload"] == [("q", 12, 20), ("orphan", 0, 10)]
    assert regions["reference"] == [("r", 12, 20)]
    assert result["upload"]["unaligned_gaps"] == 4
    assert result["upload"]["listed_unaligned_regions"] == 2
    assert result["upload"]["listed_unaligned_bases"] == 18
    assert "unaligned_intervals" not in result["upload"]["contigs"][0]


def test_runs_merge_across_mismatches_and_break_only_on_their_own_indel():
    record, = parse_paf_lines(["q\t20\t0\t13\t+\tr\t20\t0\t12\t9\t14\t60\tcg:Z:3=1X3=1X1=2I1D2=\ttp:A:P"])
    target, query = aligned_runs(record)
    # Mismatches never split a run; the insertion splits only the upload's,
    # the deletion only the reference's.
    assert target == [[0, 9], [10, 12]]
    assert query == [[0, 9], [11, 13]]
    reverse, = parse_paf_lines(["q\t20\t5\t14\t-\tr\t20\t0\t8\t7\t9\t60\tcg:Z:4=1X1I3=\ttp:A:P"])
    target, query = aligned_runs(reverse)
    assert target == [[0, 8]]
    assert query == [[9, 14], [5, 8]]


def test_long_unaligned_upload_regions_get_gc_from_the_reading_frame_pass(tmp_path):
    fasta = tmp_path / "upload.fa"
    fasta.write_text(">a\nAAAAGGGGCC\nNNTT\n>b\nGGGG\n")
    readers, composition = region_readers([("a", 2, 12), ("b", 0, 4)])
    assert assess_cds([], fasta, also_read=readers) == assess_cds([], fasta)
    rows = unaligned_rows({"upload": [("a", 2, 12), ("b", 0, 4)], "reference": [("r", 0, 9)]}, composition)
    assert rows["upload"][0] == {"sequence": "a", "start": 2, "end": 12, "length": 10,
                                 "gc_fraction_acgt": 6 / 8, "ambiguous_bases": 2}
    assert rows["upload"][1]["gc_fraction_acgt"] == 1.0
    assert rows["reference"] == [{"sequence": "r", "start": 0, "end": 9, "length": 9}]
    with pytest.raises(ValueError, match="no longer contains"):
        unaligned_rows({"upload": [("gone", 0, 5)], "reference": []}, composition)


def test_unaligned_tsv_lists_both_sides_one_based(tmp_path):
    payload = {"genes": [], "ambiguous": [], "contigs": [{"name": "q", "length": 30}]}
    unaligned = {"upload": [{"sequence": "q", "start": 0, "end": 10, "length": 10,
                             "gc_fraction_acgt": 0.123456, "ambiguous_bases": 1}],
                 "reference": [{"sequence": "r", "start": 5, "end": 25, "length": 20}]}
    write_exports(tmp_path, payload, [], unaligned)
    lines = (tmp_path / "unaligned_regions.tsv").read_text().splitlines()
    assert lines == ["side\tsequence\tstart\tend\tlength\tgc_fraction_acgt\tambiguous_bases",
                     "upload\tq\t1\t10\t10\t0.1235\t1",
                     "reference\tr\t6\t25\t20\t\t"]


def test_sequence_aligned_mostly_to_an_organelle_is_flagged():
    rows = ["mt_contig\t90\t0\t80\t+\tNC_MT\t100\t0\t80\t80\t80\t60\tcg:Z:80=\ttp:A:P",
            "mixed\t200\t0\t30\t+\tNC_MT\t100\t0\t30\t30\t30\t60\tcg:Z:30=\ttp:A:P",
            "mixed\t200\t30\t200\t+\tNC_1\t500\t0\t170\t170\t170\t60\tcg:Z:170=\ttp:A:P"]
    metrics, _ = alignment_metrics(list(parse_paf_lines(rows)), {"mt_contig": 90, "mixed": 200},
                                   {"NC_MT": 100, "NC_1": 500})
    contigs = [{"accession": "NC_MT", "name": "MT", "molecule_type": "Mitochondrion"},
               {"accession": "NC_1", "name": "I", "molecule_type": "Chromosome"}]
    found = organellar_sequences(metrics, contigs)
    assert [row["sequence"] for row in found["sequences"]] == ["mt_contig"]
    assert found["sequences"][0]["molecule_type"] == "Mitochondrion" and found["bases"] == 90
    assert organellar_sequences(metrics, None)["count"] == 0


def test_scan_checksums_wrap_case_and_compression_and_gaps(tmp_path):
    first, second = tmp_path / "a.fa", tmp_path / "gzip_without_suffix"
    first.write_text(">a description\nACGTNN\nNNRy\n>b\nACG\n")
    with gzip.open(second, "wt") as file:
        file.write(">a other description\nacgtnnnnry\n>b\nacg\n")
    a, b = scan_assembly(first), scan_assembly(second)
    assert a["checksum"] == b["checksum"]
    assert a["statistics"] == b["statistics"]
    stats = a["statistics"]
    assert (stats["sequence_length"], stats["n50"], stats["l50"]) == (13, 10, 1)
    assert (stats["ambiguous_bases"], stats["gap_runs"], stats["longest_gap"]) == (6, 1, 4)
    assert stats["gc_fraction_acgt"] == 4 / 7


@pytest.mark.parametrize("text", [">x\nACTG\n>x\nACGT", ">x\n>y\nACGT", "ACTG\n>x\nACTG", ">x\nAC-Z"])
def test_scan_rejects_malformed_inputs_early(tmp_path, text):
    p = tmp_path / "bad.fa"
    p.write_text(text)
    with pytest.raises(ValueError):
        scan_assembly(p)


def _scan_outcome(scan, path, **options):
    try:
        manifest = scan(path, **options)
    except Exception as exc:
        return type(exc).__name__, str(exc)
    manifest.pop("fingerprint")
    return manifest


@pytest.mark.parametrize("text", [
    ">a x\nACGTNN\nNNRy\n>b\nACG\n",                 # a gap across lines
    ">a\r\nACGT\r\nNNNN\r\n>b\r\nAC\r\n",          # CRLF line ends
    ">a\rACGT\rNN\r>b\rAC",                          # lone CRs, no final line end
    ">a\nACGT  \n\tAC\n",                           # whitespace around a line is stripped
    ">a\nACGTNNNNNNNNNNNNNNNNNNNNacgt\n>b\nAC\n",     # a line longer than a chunk
    ">a\nACGTACGTACGTAC GT\n",                       # a space inside a long line
    ">a\nACGTACGTACGT>CG\n",                         # ">" inside a long line
    ">a\nACGTACGTACGTAC\t\r\n",                      # a long line ending in a tab and CRLF
    ">a\nACGß\n",                                     # uppercases to ACGSS, as text mode always read it
    "ACGT\n>a\nACGT\n",                              # sequence before a header
    ">a\n\n>b\nAC\n",                                # an empty contig
    ">a\nAC\n>a\nGT\n",                              # a duplicate identifier
])
@pytest.mark.parametrize("chunk_bytes", [1, 3, 8, 1 << 20])
@pytest.mark.parametrize("compressed", [False, True])
def test_reading_in_chunks_matches_reading_line_by_line(tmp_path, text, chunk_bytes, compressed):
    path = tmp_path / "upload.fa"
    if compressed:
        with gzip.open(path, "wb") as file:
            file.write(text.encode())
    else:
        path.write_bytes(text.encode())
    assert _scan_outcome(scan_assembly, path, chunk_bytes=chunk_bytes) == _scan_outcome(assembly_scan._scan_lines, path)


@pytest.mark.parametrize("data", [
    b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR",   # an image under a FASTA name
    b">a\nACGT\n>b\xff\nAC\n",                 # a header that is not text
    b">a\nACGTACGTACGT\xffGT\n",                # sequence that is not text
])
@pytest.mark.parametrize("chunk_bytes", [1, 8, 1 << 20])
def test_bytes_that_are_not_text_are_named_plainly(tmp_path, data, chunk_bytes):
    path = tmp_path / "upload.fa"
    path.write_bytes(data)

    outcome = _scan_outcome(scan_assembly, path, chunk_bytes=chunk_bytes)

    assert outcome == ("ValueError", assembly_scan.NOT_TEXT)
    assert outcome == _scan_outcome(assembly_scan._scan_lines, path)


def test_scan_progress_counts_bytes_of_the_file_as_stored(tmp_path):
    path = tmp_path / "upload.fa.gz"
    with gzip.open(path, "wt") as file:
        file.write(">a\n" + "ACGTNNNNAC\n" * 50_000)
    seen = []
    scan_assembly(path, on_counts=lambda counts, read: seen.append((counts[0], read)), chunk_bytes=64 * 1024)
    assert len(seen) > 1
    assert [read for _length, read in seen] == sorted(read for _length, read in seen)
    assert 0 < seen[-1][1] <= path.stat().st_size
    assert seen[-1][0] == 500_000


def test_reference_scan_is_reused_until_the_fasta_changes(tmp_path, monkeypatch):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">a\nACGTACGT\n>b\nGGCC\n")
    first, reused = cached_reference_scan(fasta)
    assert not reused and (tmp_path / "ref.fa.scan.json").is_file()
    with monkeypatch.context() as patch:
        patch.setattr(assembly_scan, "scan_assembly", lambda *a, **k: pytest.fail("rescanned an unchanged reference"))
        second, reused = cached_reference_scan(fasta)
    assert reused and second["checksum"] == first["checksum"] and second["contigs"] == first["contigs"]
    fasta.write_text(">a\nACGTACGTAA\n>b\nGGCC\n")
    third, reused = cached_reference_scan(fasta)
    assert not reused and third["contigs"]["a"] == 10
    assert not list(tmp_path.glob(".*.tmp"))


def test_a_corrupt_or_unwritable_reference_cache_only_costs_a_rescan(tmp_path, monkeypatch):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">a\nACGT\n")
    cache = tmp_path / "ref.fa.scan.json"
    cache.write_text("{not json")
    scan, reused = cached_reference_scan(fasta)
    assert not reused and scan["contigs"] == {"a": 4}
    assert cached_reference_scan(fasta)[1] is True
    cache.unlink()

    def refuse(self, target):
        raise OSError("read-only")

    monkeypatch.setattr(Path, "replace", refuse)
    scan, reused = cached_reference_scan(fasta)
    assert not reused and scan["contigs"] == {"a": 4}
    assert not cache.exists() and not list(tmp_path.glob(".*.tmp"))


def _gff_rows(path, kind):
    return [line.split("\t") for line in path.read_text().splitlines() if f"\t{kind}\t" in line]


def test_gff_escapes_attributes_and_writes_a_disrupted_model_flagged_not_left_out(tmp_path):
    gene = {"reference_id": 1, "name": "name;with=delimiter", "reference_contig": "r",
            "reference_start": 1, "reference_stop": 20, "contig": "q", "start": 5, "stop": 20,
            "strand": -1, "evidence": ["nucleotide"], "cds": {"status": "partial", "segments": [[5, 10]]}}
    payload = {"genes": [gene], "ambiguous": [], "contigs": [{"name": "q", "length": 30}]}
    write_exports(tmp_path, payload, [])
    path = tmp_path / "transferred_genes.gff3"
    assert "name%3Bwith%3Ddelimiter" in path.read_text()
    [row] = _gff_rows(path, "gene")
    assert row[2:8] == ["gene", "5", "20", ".", "-", "."] and "valid_ORF=false" in row[8]
    assert "reading_frame=partial" in row[8]
    assert [r[2:8] for r in _gff_rows(path, "CDS")] == [["CDS", "5", "10", ".", "-", "0"]]
    assert "Parent=candidate_1.mRNA" in _gff_rows(path, "exon")[0][8]
    assert (tmp_path / "unsupported_genes.tsv").read_text().startswith("reference_id\t")
    assert not (tmp_path / "transferred_proteins.faa").exists(), "written only when the comparison passes proteins"


@pytest.mark.parametrize("strand,phases", [(1, ["0", "2", "0"]), (-1, ["1", "0", "0"])])
def test_gff_models_carry_cds_phases_in_the_direction_of_transcription(tmp_path, strand, phases):
    # Segments of 10, 11 and 9 bases. Plus strand: 0, then 10 and 21 bases before (phases 0, 2, 0);
    # minus strand, read from 79 down: 0, 9 and 20 bases before 71-79, 41-51 and 11-20 (0, 0, 1).
    gene = {"reference_id": 7, "name": "ACT1", "type": "PROTEIN_CODING", "product": "actin", "contig": "q",
            "start": 1, "stop": 100, "strand": strand, "evidence": ["nucleotide", "protein"],
            "cds": {"status": "intact", "source": "reference_model", "segments": [[11, 20], [41, 51], [71, 79]]}}
    noncoding = {"reference_id": 8, "name": "lnc1", "type": "NCRNA", "contig": "q", "start": 150, "stop": 180,
                 "strand": 1, "evidence": ["nucleotide"], "cds": {"status": "not_assessed"}}
    payload = {"genes": [gene, noncoding], "ambiguous": [], "contigs": [{"name": "q", "length": 300}]}
    write_exports(tmp_path, payload, [])
    path = tmp_path / "transferred_genes.gff3"
    genes = _gff_rows(path, "gene")
    assert "gene_biotype=protein_coding" in genes[0][8] and "product=actin" in genes[0][8]
    assert "valid_ORF=true" in genes[0][8] and "cds_source=reference_model" in genes[0][8]
    assert "gene_biotype=ncrna" in genes[1][8] and "valid_ORF" not in genes[1][8]
    [rna] = _gff_rows(path, "mRNA")
    assert rna[3:5] == ["11", "79"] and "Parent=candidate_7" in rna[8]
    assert [(r[3], r[4]) for r in _gff_rows(path, "exon")] == [("11", "20"), ("41", "51"), ("71", "79")]
    cds = _gff_rows(path, "CDS")
    assert [r[7] for r in cds] == phases and all("ID=candidate_7.CDS" in r[8] for r in cds)


def test_intact_genes_proteins_are_written_named_by_their_gff_ids(tmp_path):
    gene = {"reference_id": 7, "name": "ACT1", "protein_accession": "NP_116614.1", "contig": "q", "start": 1,
            "stop": 100, "strand": -1, "evidence": ["nucleotide"],
            "cds": {"status": "intact", "source": "reference_model", "segments": [[11, 20], [41, 79]]}}
    other = {**gene, "reference_id": 9, "name": "BROKEN", "cds": {"status": "frameshift", "segments": [[1, 10]]}}
    write_exports(tmp_path, {"genes": [gene, other], "ambiguous": [], "contigs": [{"name": "q", "length": 300}]},
                  [], proteins={7: "M" + "A" * 99})
    text = (tmp_path / "transferred_proteins.faa").read_text()
    assert text.splitlines()[0] == ">candidate_7 gene=ACT1 reference_protein=NP_116614.1 locus=q:11-79(-)"
    assert text.splitlines()[1:] == ["M" + "A" * 59, "A" * 40]
    assert "BROKEN" not in text


def test_a_protein_only_gene_says_its_ends_are_estimated_and_keeps_its_coding_span(tmp_path):
    gene = {"reference_id": 2, "name": "P", "reference_contig": "r", "reference_start": 1, "reference_stop": 90,
            "contig": "q", "start": 3, "stop": 28, "strand": 1, "evidence": ["protein"],
            "span": {"coding_start": 8, "coding_stop": 25, "five_prime_bases": 5, "three_prime_bases": 3},
            "cds": {"status": "intact", "source": "protein_alignment", "segments": [[8, 25]]}}
    write_exports(tmp_path, {"genes": [gene], "ambiguous": [], "contigs": [{"name": "q", "length": 30}]}, [])
    row = next(line for line in (tmp_path / "transferred_genes.gff3").read_text().splitlines() if "\tgene\t" in line)
    assert "\tgene\t3\t28\t" in row and "coding_span=8-25" in row
    assert "ends%20estimated%20from%20the%20reference%20gene%27s%20untranslated%20lengths" in row


def test_outcomes_include_unplaced_reference_and_disjoint_totals():
    index = {1: {"contig": "r", "start": 1, "stop": 10},
             2: {"contig": "missing", "start": 1, "stop": 10}}
    outcomes, unsupported = gene_outcomes(index, {"genes": [], "ambiguous": []}, {"r": 20})
    assert sum(row["outcomes"]["unsupported"] for row in outcomes.values()) == 2
    assert unsupported[1]["reason"] == "reference_contig_not_in_fasta"


def test_a_reference_copy_sharing_a_locus_is_its_own_outcome_and_export_row(tmp_path):
    # Reference genes 1-3 are copies; 2 holds the upload's one locus (one_gene_per_locus).
    index = {i: {"contig": "r", "start": 1, "stop": 10, "name": f"g{i}"} for i in (1, 2, 3, 4)}
    kept = {"reference_id": 2, "name": "g2", "reference_contig": "r", "reference_start": 1, "reference_stop": 10,
            "contig": "q", "start": 5, "stop": 20, "strand": 1, "evidence": ["protein"],
            "cds": {"status": "intact", "segments": [[5, 20]]},
            "also_matches": [{"reference_id": 1, "name": "g1"}, {"reference_id": 3, "name": "g,3"}]}
    shared = [{"reference_id": i, "name": f"g{i}", "reference_contig": "r", "reference_start": 1, "reference_stop": 10,
               "contig": "q", "start": 5, "stop": 20, "strand": 1, "evidence": ["protein"],
               "cds": {"status": "not_assessed"}, "reason": "locus_held_by_another_reference_gene",
               "locus_gene": {"reference_id": 2, "name": "g2"}} for i in (1, 3)]
    payload = {"genes": [kept], "ambiguous": [], "shared_locus": shared, "contigs": [{"name": "q", "length": 30}]}
    outcomes, not_transferred = gene_outcomes(index, payload, {"r": 20})
    assert outcomes["r"]["outcomes"] == {"candidate": 1, "shared_locus": 2, "unsupported": 1}
    assert outcomes["r"]["evidence"] == {"protein": 1}, "evidence counts the transferred gene only"
    assert [(g["reference_id"], g["reason"]) for g in not_transferred] == [
        (1, "locus_held_by_another_reference_gene"), (3, "locus_held_by_another_reference_gene"),
        (4, "no_qualifying_placement")]

    write_exports(tmp_path, payload, not_transferred)
    rows = [line.split("\t") for line in (tmp_path / "unsupported_genes.tsv").read_text().splitlines()]
    header = rows[0]
    first = dict(zip(header, rows[1]))
    assert (first["reference_id"], first["contig"], first["start"], first["stop"], first["evidence"]) == ("1", "q", "5", "20", "protein")
    assert first["reason"] == "locus_held_by_another_reference_gene" and first["locus_gene"] == "g2"
    assert dict(zip(header, rows[3]))["locus_gene"] == ""
    candidate = dict(zip(*[line.split("\t") for line in (tmp_path / "candidate_genes.tsv").read_text().splitlines()]))
    assert candidate["also_matches"] == "g1,g,3"
    [gene] = _gff_rows(tmp_path / "transferred_genes.gff3", "gene")
    assert "also_matches=g1,g%2C3" in gene[8]
    # A result written before the rule has neither field.
    old = {"genes": [{k: v for k, v in kept.items() if k != "also_matches"}], "ambiguous": [],
           "contigs": [{"name": "q", "length": 30}]}
    assert gene_outcomes(index, old, {"r": 20})[0]["r"]["outcomes"] == {"candidate": 1, "unsupported": 3}


def test_an_unplaced_gene_crossing_a_circular_origin_says_so():
    index = {1: {"contig": "mt", "start": 15, "stop": 25}}
    _outcomes, unsupported = gene_outcomes(index, {"genes": [], "ambiguous": []}, {"mt": 20})
    assert unsupported[0]["reason"] == "reference_crosses_sequence_origin"


def test_timeout_receipt_keeps_measured_and_unavailable_distinct(tmp_path):
    path = tmp_path / "receipt.json"
    receipt = RunReceipt(path, ["alignment", "projection"], job_id="test")
    with pytest.raises(subprocess.TimeoutExpired):
        with receipt.stage("alignment", threads=4):
            raise subprocess.TimeoutExpired("minimap2", 3)
    receipt.finish("timed_out")
    data = json.loads(path.read_text())
    assert data["stages"][0]["outcome"] == "timed_out"
    assert data["stages"][0]["wall_seconds"] >= 0
    assert data["stages"][0]["stage_peak_rss_bytes"] is None
    assert data["stages"][1]["outcome"] == "not_run"
    assert data["stages"][1]["wall_seconds"] is None


@pytest.mark.parametrize('row', [
    'q\t30',
    'q\tbad\t0\t3\t+\tr\t3\t0\t3\t3\t3\t60',
    'q\t3\t0\t3\t?\tr\t3\t0\t3\t3\t3\t60',
])
def test_strict_paf_rejects_bad_rows_instead_of_partial_success(row):
    with pytest.raises(ValueError):
        list(parse_paf_lines([row], strict=True))
