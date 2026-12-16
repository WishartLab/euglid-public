"""The submission's own map (services/submission_map.py) and its backfill for
results saved before comparisons wrote one (pipelines/submission_map.py)."""
import json

import pytest

from pipelines import submission_map as backfill
from schemas import SubmissionMapRequest
from services import submission_map as maps
from services.submission_map import (
    MAP_FILE, build_from_artifacts, build_map, combine_readers, fit_map, gc_readers, gc_window,
)

CONTIGS = [("ctg_b", 5_000), ("ctg_a", 3_000), ("unplaced_7", 1_200)]


def _gene(**overrides):
    gene = {"reference_id": 11, "gene_id": 851236, "name": "FLO9", "type": "PROTEIN_CODING",
            "product": "Flocculation protein", "contig": "ctg_b", "start": 100, "stop": 900, "strand": -1,
            "reference_contig": "NC_1.1", "reference_start": 2_000, "reference_stop": 2_800, "reference_strand": -1,
            "coverage": 0.98765, "identity": 0.991234, "mapq": 60, "evidence": ["nucleotide", "protein"],
            "cds": {"status": "intact", "source": "reference_model", "segments": [[100, 300], [500, 900]]},
            "protein": {"identity": 0.95, "coverage": 1.0, "frameshifts": 0, "stop_codons": 0}}
    return {**gene, **overrides}


def _alignment(chr_, start, end, strand="+", pident=99.5):
    return {"id": "a", "target": {"chr": "NC_1.1", "start": 10, "end": 10 + end - start},
            "query": {"chr": chr_, "start": start, "end": end}, "strand": strand, "pident": pident,
            "length": end - start + 1}


def _features(payload, source):
    return [f for f in payload["cgview"]["features"] if f["source"] == source]


def test_every_upload_sequence_is_on_the_map_in_upload_order_with_its_own_name():
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS,
                        genes=[_gene()], alignments=[_alignment("ctg_b", 1, 4_000)])
    contigs = payload["cgview"]["sequence"]["contigs"]
    assert [(c["name"], c["length"], c["label"]) for c in contigs] == [(n, l, n) for n, l in CONTIGS]
    # No feature mentions ctg_a or unplaced_7, and they are still on the map.
    assert payload["sequences"] == {"count": 3, "length": 9_200}
    assert payload["cgview"]["backbone"]["decoration"] == "arc"
    assert payload["cgview"]["backbone"]["thickness"] == 18


def test_transferred_genes_keep_their_reference_locus_and_evidence_and_say_so():
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS, genes=[
        _gene(), _gene(reference_id=12, name="PROT", evidence=["protein"], cds={"status": "partial"}),
        _gene(reference_id=13, name="NUC", evidence=None, cds={"status": "not_assessed"}),
        _gene(reference_id=14, contig="not_in_upload")])
    genes = _features(payload, "transferred-gene")
    assert [g["legend"] for g in genes] == ["Transferred: nucleotide + protein", "Transferred: protein only",
                                           "Transferred: nucleotide only"]
    first = genes[0]
    assert (first["contig"], first["start"], first["stop"], first["strand"]) == ("ctg_b", 100, 900, -1)
    assert first["locations"] == [[100, 300], [500, 900]]
    assert first["meta"]["reference_locus"] == {"contig": "NC_1.1", "start": 2_000, "stop": 2_800, "strand": -1}
    assert first["meta"]["coverage"] == 0.9877 and first["meta"]["reading_frame"] == "intact"
    assert "projected_reading_frame" not in first["meta"]
    replaced = _features(build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS, genes=[
        _gene(cds={"status": "intact", "source": "protein_alignment", "segments": [[100, 900]],
                   "projected_model": {"status": "frameshift"}})]), "transferred-gene")[0]
    assert (replaced["meta"]["cds_source"], replaced["meta"]["projected_reading_frame"]) == ("protein_alignment", "frameshift")
    assert "locations" not in genes[1]
    assert "coding_span" not in genes[0]["meta"]
    estimated = _features(build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS, genes=[
        _gene(reference_id=15, evidence=["protein"], span={"coding_start": 150, "coding_stop": 850,
                                                         "five_prime_bases": 50, "three_prime_bases": 50})]),
        "transferred-gene")[0]
    assert estimated["meta"]["coding_span"] == [150, 850] and estimated["meta"]["untranslated_added"] == [50, 50]
    assert payload["layers"]["transferred_genes"]["evidence"] == {"nucleotide+protein": 1, "protein": 1, "nucleotide": 1}
    track = payload["cgview"]["tracks"][0]
    assert track["name"] == "Genes transferred from GCF_1.1" and track["separateFeaturesBy"] == "strand"


def test_a_gene_with_several_loci_is_drawn_at_every_one_without_choosing():
    entry = {"reference_id": 20, "gene_id": 5, "name": "PAU1", "product": "seripauperin",
             "placements": [{"contig": "ctg_a", "start": 10, "stop": 400, "strand": 1, "evidence": "nucleotide", "identity": 0.99},
                            {"contig": "ctg_b", "start": 4_500, "stop": 4_900, "strand": -1, "evidence": "protein", "identity": 0.97}]}
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS, several_loci=[entry])
    loci = _features(payload, "transferred-locus")
    assert [(f["contig"], f["meta"]["locus"], f["meta"]["loci"]) for f in loci] == [("ctg_a", 1, 2), ("ctg_b", 2, 2)]
    assert {f["legend"] for f in loci} == {"Transferred: several loci"}
    assert payload["layers"]["transferred_genes"]["several_loci_genes"] == 1


def test_alignments_take_the_comparison_identity_steps_and_the_reference_chromosome_name():
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS,
                        alignments=[_alignment("ctg_b", 1, 2_000, pident=99.2),
                                    _alignment("ctg_b", 2_500, 4_000, strand="-", pident=93.0),
                                    _alignment("ctg_a", 1, 1_500, pident=None)],
                        reference_names={"NC_1.1": "VII"})
    blocks = _features(payload, "alignment")
    assert [(b["name"], b["legend"], b["strand"]) for b in blocks] == [
        ("VII", "Aligned ≥ 99%", 1), ("VII (inverted)", "Aligned 90–95%", -1),
        ("VII", "Aligned, identity not recorded", 1)]
    assert blocks[0]["meta"]["reference_contig"] == "NC_1.1" and blocks[0]["meta"]["reference_name"] == "VII"
    track = next(t for t in payload["cgview"]["tracks"] if t["name"].startswith("Alignment"))
    assert track["labelPlacement"] == "inside"
    legend = [item["name"] for item in payload["cgview"]["legend"]["items"]]
    assert legend == ["Aligned ≥ 99%", "Aligned 90–95%", "Aligned, identity not recorded"]


def _difference(start, end, kind="insertion"):
    return {"type": kind, "size": end - start, "orientation": "+", "evidence": "CIGAR", "note": None,
            "reference": {"sequence": "NC_1.1", "start": 10, "end": 10},
            "upload": {"sequence": "ctg_b", "start": start, "end": end}}


def test_a_map_within_the_limits_is_drawn_whole(monkeypatch):
    monkeypatch.setattr(maps, "DRAWN_LIMIT", 3)
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS,
                        alignments=[_alignment("ctg_b", 1, 100), _alignment("ctg_b", 200, 300)],
                        differences=[_difference(10, 20), _difference(30, 40)])
    assert len(_features(payload, "alignment")) == 2 and len(_features(payload, "difference")) == 2
    assert "drawn" not in payload["layers"]["alignment"] and "drawn" not in payload["layers"]["differences"]


def test_a_map_too_large_to_draw_joins_nearby_alignments_and_draws_the_larger_differences(monkeypatch):
    monkeypatch.setattr(maps, "DRAWN_LIMIT", 3)
    monkeypatch.setattr(maps, "ALIGNMENT_SPAN_GAP", 100)
    monkeypatch.setattr(maps, "DIFFERENCE_DRAW_MIN", 50)
    other = dict(_alignment("ctg_b", 500, 700), target={"chr": "NC_2.1", "start": 1, "end": 200})
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS,
                        alignments=[_alignment("ctg_b", 1, 100, pident=99.5),
                                    _alignment("ctg_b", 150, 450, strand="-", pident=95.5),
                                    _alignment("ctg_b", 2_000, 2_100), other],
                        differences=[_difference(10, 20), _difference(30, 40), _difference(100, 400, "inversion"),
                                     _difference(1_000, 1_005),
                                     # a deletion is a point on the upload, kept by what it removed
                                     {**_difference(2_000, 2_000, "deletion"), "size": 900}],
                        reference_names={"NC_1.1": "VII"})
    spans = sorted(_features(payload, "alignment"), key=lambda f: (f["meta"]["reference_contig"], f["start"]))
    # 1-100 and 150-450 lie within 100 bp: one stretch; 2,000-2,100 is too far;
    # the alignment to another reference sequence is never joined to these.
    assert [(f["start"], f["stop"], f["meta"]["kind"]) for f in spans] == [
        (1, 450, "alignment_span"), (2_000, 2_100, "alignment"), (500, 700, "alignment")]
    span = spans[0]
    assert span["meta"]["blocks"] == 2 and span["meta"]["orientation"] == "both" and span["name"] == "VII"
    assert span["meta"]["identity"] == round((99.5 * 100 + 95.5 * 301) / 401, 2) and span["legend"] == "Aligned 95–99%"
    assert payload["layers"]["alignment"] == {**payload["layers"]["alignment"], "alignments": 4,
                                              "drawn": {"as": "spans", "count": 3, "gap": 100}}
    assert [f["legend"] for f in _features(payload, "difference")] == ["Inversion", "Deletion"]
    assert payload["layers"]["differences"]["drawn"] == {"count": 2, "min_length": 50}
    legend = [item["name"] for item in payload["cgview"]["legend"]["items"]]
    assert "Insertion" not in legend and "Inversion" in legend and "Deletion" in legend
    # Fitting again changes nothing.
    again = fit_map(json.loads(json.dumps(payload)))
    assert again == json.loads(json.dumps(payload))


def test_too_many_large_differences_draw_only_the_largest(monkeypatch):
    monkeypatch.setattr(maps, "DRAWN_LIMIT", 3)
    monkeypatch.setattr(maps, "DIFFERENCE_DRAW_MIN", 50)
    # Every one is over the size floor, as 311,228 duplications of CHM13 were.
    sizes = [60, 400, 90, 300, 70]
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS,
                        differences=[_difference(100 * i, 100 * i + size) for i, size in enumerate(sizes)])
    assert sorted(f["meta"]["size"] for f in _features(payload, "difference")) == [90, 300, 400]
    assert payload["layers"]["differences"]["drawn"] == {"count": 3, "min_length": 90}
    assert fit_map(json.loads(json.dumps(payload))) == json.loads(json.dumps(payload))


def test_unaligned_stretches_and_differences_move_from_half_open_to_one_based():
    unaligned = [{"sequence": "ctg_a", "start": 0, "end": 1_000, "length": 1_000, "gc_fraction_acgt": 0.61,
                  "ambiguous_bases": 3}]
    differences = [{"type": "deletion", "size": 5_584, "orientation": "+", "evidence": "CIGAR", "note": ".",
                    "reference": {"sequence": "NC_1.1", "start": 100, "end": 5_684},
                    "upload": {"sequence": "ctg_b", "start": 4_999, "end": 4_999}},
                   {"type": "inversion", "size": 300, "orientation": "-", "evidence": "alignment", "note": None,
                    "reference": {"sequence": "NC_1.1", "start": 10, "end": 310},
                    "upload": {"sequence": "ctg_b", "start": 1_000, "end": 1_300}}]
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS,
                        unaligned=unaligned, differences=differences)
    [gap] = _features(payload, "not-aligned")
    assert (gap["start"], gap["stop"], gap["meta"]["length"], gap["meta"]["gc_fraction_acgt"]) == (1, 1_000, 1_000, 0.61)
    deletion, inversion = _features(payload, "difference")
    # A deletion is a point between two upload bases, drawn on the base after
    # it, and kept inside the sequence at its end.
    assert (deletion["start"], deletion["stop"], deletion["legend"]) == (5_000, 5_000, "Deletion")
    assert "note" not in deletion["meta"] and deletion["meta"]["size"] == 5_584
    assert (inversion["start"], inversion["stop"]) == (1_001, 1_300)


def test_gc_is_measured_in_windows_and_plotted_in_map_coordinates():
    readers, windows, window = gc_readers({"s1": 2_500, "s2": 1_000})
    assert window == gc_window(3_500) == 1_000
    readers["s1"]("G" * 1_000 + "A" * 1_000 + "N" * 500)
    readers["s2"]("GCAT" * 250)
    assert windows["s1"] == [(0, 1_000, 1.0), (1_000, 2_000, 0.0), (2_000, 2_500, None)]
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=[("s1", 2_500), ("s2", 1_000)],
                        gc_windows=windows, gc_window_size=window, gc_fraction=0.4)
    [plot] = payload["cgview"]["plots"]
    assert plot["positions"] == [1, 1_001, 2_001, 2_501]
    # A window with no A/C/G/T sits on the baseline instead of reading as 0% GC.
    assert plot["scores"] == [1.0, 0.0, 0.4, 0.5]
    assert (plot["baseline"], plot["legend"]) == (0.4, "GC Content")
    assert payload["layers"]["gc_content"] == {"recorded": True, "window": 1_000, "reason": None}


def test_large_uploads_get_wider_gc_windows():
    assert gc_window(3_100_000_000) == 155_000
    assert gc_window(12_000_000) == 1_000


def test_combined_readers_call_each_reader_of_a_sequence():
    seen = []
    readers = combine_readers({"s1": lambda seq: seen.append(("a", seq))},
                              {"s1": lambda seq: seen.append(("b", seq)), "s2": lambda seq: seen.append(("c", seq))})
    readers["s1"]("ACGT")
    readers["s2"]("GG")
    assert seen == [("a", "ACGT"), ("b", "ACGT"), ("c", "GG")]


def test_empty_layers_leave_no_track_or_legend_entry():
    payload = build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=CONTIGS,
                        gc_windows=None, gc_reason="Not recorded")
    assert payload["cgview"]["tracks"] == [] and payload["cgview"]["legend"]["items"] == []
    assert payload["layers"]["gc_content"] == {"recorded": False, "window": None, "reason": "Not recorded"}
    with pytest.raises(ValueError, match="each upload sequence once"):
        build_map(job_id="job_1", reference_accession="GCF_1.1", contigs=[("a", 10), ("a", 10)])


def _saved_result(directory, with_genes=True):
    directory.mkdir(parents=True)
    (directory / "comparison.metadata.json").write_text(json.dumps({"report_format": "assembly-report-v3"}))
    (directory / "comparison.json").write_text(json.dumps({
        "target": {"id": "GCF_1.1"}, "query": {"chromosomes": [{"name": "zz", "length": 10}]},
        "alignments": [_alignment("ctg_b", 1, 4_000)]}))
    if with_genes:
        (directory / "genes.json").write_text(json.dumps({
            "contigs": [{"name": name, "length": length} for name, length in CONTIGS],
            "genes": [_gene()], "ambiguous": []}))
    (directory / "assembly.report.json").write_text(json.dumps({
        "reference_contigs": {"NC_1.1": {"name": "I", "molecule_type": "Chromosome"}},
        "upload_statistics": {"gc_fraction_acgt": 0.38}}))
    (directory / "unaligned_regions.tsv").write_text(
        "side\tsequence\tstart\tend\tlength\tgc_fraction_acgt\tambiguous_bases\n"
        "upload\tctg_a\t1001\t3000\t2000\t0.4012\t0\n"
        "reference\tNC_1.1\t1\t500\t500\t\t\n")
    (directory / "assembly_differences.bedpe").write_text(
        "#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2\ttype\tsize\tevidence\tnote\n"
        "NC_1.1\t100\t200\tctg_b\t4000\t4100\tinsertion_1\t.\t+\t+\tinsertion\t100\tCIGAR\t.\n")


def test_a_saved_result_is_mapped_from_its_artifacts_without_gc(tmp_path):
    directory = tmp_path / "job_saved1"
    _saved_result(directory)
    payload = build_from_artifacts(directory, job_id="job_saved1")
    assert payload["built_from"] == "saved artifacts"
    assert [c["name"] for c in payload["cgview"]["sequence"]["contigs"]] == ["ctg_b", "ctg_a", "unplaced_7"]
    [gap] = _features(payload, "not-aligned")
    assert (gap["contig"], gap["start"], gap["stop"]) == ("ctg_a", 1_001, 3_000)
    [insertion] = _features(payload, "difference")
    assert (insertion["start"], insertion["stop"], insertion["legend"]) == (4_001, 4_100, "Insertion")
    assert _features(payload, "alignment")[0]["name"] == "I"
    assert payload["cgview"]["plots"] == []
    assert payload["layers"]["gc_content"]["recorded"] is False
    assert "upload FASTA has since been removed" in payload["layers"]["gc_content"]["reason"]


def test_a_result_without_genes_still_maps_its_sequences_and_alignment(tmp_path):
    directory = tmp_path / "job_saved2"
    _saved_result(directory, with_genes=False)
    payload = build_from_artifacts(directory, job_id="job_saved2")
    # Without genes.json the comparison's own sequence list names the upload.
    assert [c["name"] for c in payload["cgview"]["sequence"]["contigs"]] == ["zz"]
    assert payload["layers"]["transferred_genes"]["recorded"] is False


def test_a_result_without_its_comparison_cannot_be_mapped(tmp_path):
    (tmp_path / "job_x").mkdir()
    with pytest.raises(FileNotFoundError, match="comparison.json"):
        build_from_artifacts(tmp_path / "job_x", job_id="job_x")


@pytest.fixture
def uploads(tmp_path, monkeypatch):
    root = tmp_path / "uploads"
    root.mkdir()
    monkeypatch.setattr(backfill.settings, "uploads_dir", root)
    monkeypatch.setattr(backfill.settings, "data_dir", tmp_path / "data")
    return root


def test_the_backfill_writes_a_map_once_and_never_over_the_pipelines(uploads):
    directory = uploads / "job_saved3"
    _saved_result(directory)
    request = SubmissionMapRequest(job_id="job_saved3", upload_dir=str(directory))
    result = backfill.run(request)
    assert (result.success, result.built, result.sequences, result.gc_recorded) == (True, True, 3, False)
    assert json.loads((directory / MAP_FILE).read_text())["built_from"] == "saved artifacts"
    assert backfill.run(request).skipped == "exists"
    assert backfill.run(SubmissionMapRequest(job_id="job_saved3", upload_dir=str(directory), force=True)).built
    (directory / MAP_FILE).write_text(json.dumps({"built_from": "pipeline"}))
    forced = backfill.run(SubmissionMapRequest(job_id="job_saved3", upload_dir=str(directory), force=True))
    assert forced.skipped == "built by the pipeline"
    assert json.loads((directory / MAP_FILE).read_text()) == {"built_from": "pipeline"}


def test_the_backfill_fits_a_pipeline_map_too_large_to_draw_keeping_its_gc_plot(uploads, monkeypatch):
    directory = uploads / "job_big"
    _saved_result(directory)
    # Written by the pipeline before maps were fitted, with its GC plot.
    payload = build_map(job_id="job_big", reference_accession="GCF_1.1", contigs=CONTIGS,
                        alignments=[_alignment("ctg_b", 1, 100), _alignment("ctg_b", 200, 300)],
                        gc_windows={"ctg_b": [(0, 1_000, 0.4)]}, gc_window_size=1_000, built_from="pipeline")
    (directory / MAP_FILE).write_text(json.dumps(payload))
    monkeypatch.setattr(maps, "DRAWN_LIMIT", 1)

    result = backfill.run(SubmissionMapRequest(job_id="job_big", upload_dir=str(directory), force=True))
    assert (result.success, result.fitted, result.built, result.gc_recorded) == (True, True, False, True)
    fitted = json.loads((directory / MAP_FILE).read_text())
    assert fitted["built_from"] == "pipeline" and fitted["cgview"]["plots"] == payload["cgview"]["plots"]
    assert fitted["layers"]["alignment"]["drawn"]["count"] == 1
    assert backfill.run(SubmissionMapRequest(job_id="job_big", upload_dir=str(directory), force=True)).skipped \
        == "built by the pipeline"


def test_the_backfill_skips_unfinished_results_and_refuses_other_directories(uploads, tmp_path):
    (uploads / "job_running").mkdir()
    assert backfill.run(SubmissionMapRequest(job_id="job_running", upload_dir=str(uploads / "job_running"))).skipped == "incomplete"
    elsewhere = tmp_path / "elsewhere" / "job_saved4"
    _saved_result(elsewhere)
    outside = backfill.run(SubmissionMapRequest(job_id="job_saved4", upload_dir=str(elsewhere)))
    assert not outside.success and "not under shared data storage" in outside.error
    _saved_result(uploads / "job_saved5")
    mismatched = backfill.run(SubmissionMapRequest(job_id="job_other", upload_dir=str(uploads / "job_saved5")))
    assert not mismatched.success and "not the upload directory" in mismatched.error
    assert not (uploads / "job_saved5" / MAP_FILE).exists()
