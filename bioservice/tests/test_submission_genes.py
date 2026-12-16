import json
from dataclasses import replace

import pytest

from services.submission_genes import load_genes, project_genes
from tools.minimap2 import parse_paf_lines


def record(cigar="100=", query_end=100, target_end=100, strand="+", mapq=60):
    return next(parse_paf_lines([f"upload\t500\t0\t{query_end}\t{strand}\tref\t500\t0\t{target_end}\t90\t100\t{mapq}\ttp:A:P\tcg:Z:{cigar}"]))


def gene(start=11, stop=90, strand=1):
    return {"id": 1, "name": "TEST", "contig": "ref", "start": start, "stop": stop, "strand": strand}


def project(g, *records):
    return project_genes({"ref": [g]}, records)


@pytest.mark.parametrize("strand,expected", [("+", (11, 30, 1)), ("-", (71, 90, -1))])
def test_exact_projection_strands(strand, expected):
    hits, ambiguous = project(gene(11, 30), record(strand=strand))
    assert ambiguous == []
    assert (hits[0]["start"], hits[0]["stop"], hits[0]["strand"]) == expected
    assert hits[0]["identity"] == hits[0]["coverage"] == 1


def test_insertion_shifts_coordinates_without_proportional_scaling():
    hits, _ = project(gene(51, 90), record("50=10I50=", query_end=110))
    assert (hits[0]["start"], hits[0]["stop"]) == (61, 100)


def test_deletion_and_mismatches_use_gene_local_identity():
    hits, _ = project(gene(1, 100), record("40=5D5X50=", query_end=95))
    assert hits[0]["coverage"] == .95
    assert hits[0]["identity"] == .90
    # Excellent chromosome-wide identity cannot rescue a divergent gene.
    assert project(gene(41, 50), record("40=10X50="))[0] == []


def test_insertions_count_against_identity():
    hits, _ = project(gene(1, 100), record("50=10I50=", query_end=110))
    assert hits[0]["identity"] == .9091


@pytest.mark.parametrize("rec", [record(mapq=0), record(mapq=255), replace(record(), alignment_type="S")])
def test_unreliable_mapping_is_omitted(rec):
    assert project(gene(), rec) == ([], [])


def test_low_coverage_and_deleted_genes_are_omitted():
    assert project(gene(1, 120), record()) == ([], [])
    assert project(gene(51, 100), record("50=50D", query_end=50)) == ([], [])


def test_duplicate_placements_are_reported_with_every_locus():
    supported, ambiguous = project(gene(), record(), replace(record(), query_name="other"))
    assert supported == []
    assert len(ambiguous) == 1
    entry = ambiguous[0]
    assert (entry["reference_id"], entry["name"], entry["reference_contig"]) == (1, "TEST", "ref")
    assert [(p["evidence"], p["contig"], p["start"], p["stop"]) for p in entry["placements"]] == [
        ("nucleotide", "other", 11, 90), ("nucleotide", "upload", 11, 90),
    ]
    # The same alignment twice is one placement, not an ambiguity.
    assert len(project(gene(), record(), record())[0]) == 1


@pytest.mark.parametrize("cigar", [None, "100M", "99=", "100=bad"])
def test_missing_or_invalid_cigar_fails(cigar):
    with pytest.raises(ValueError):
        project(gene(), replace(record(), cigar=cigar))


def test_reference_genes_must_match_fasta_and_have_valid_coordinates(tmp_path):
    path = tmp_path / "genes.jsonl"
    path.write_text(json.dumps(gene(1, 501)))
    with pytest.raises(ValueError, match="Invalid reference gene coordinates"):
        load_genes(path, {"ref": 500})
    path.write_text(json.dumps(gene()))
    with pytest.raises(ValueError, match="no genes on the local FASTA"):
        load_genes(path, {"different": 500})


def test_a_gene_crossing_the_origin_of_an_organelle_genome_is_unplaced(tmp_path):
    # NCBI gives a gene crossing a circular sequence's origin coordinates past
    # its end (Arabidopsis nad5: 234,352-396,144 on a 367,808 bp mitochondrion).
    path = tmp_path / "genes.jsonl"
    path.write_text(json.dumps({**gene(), "id": 1}) + "\n" +
                    json.dumps({**gene(), "id": 2, "contig": "mt", "start": 400, "stop": 620}) + "\n")
    genes, total, unplaced = load_genes(path, {"ref": 500, "mt": 500}, circular={"mt"})
    assert (total, unplaced) == (2, 1) and list(genes) == ["ref"]
    with pytest.raises(ValueError, match="Invalid reference gene coordinates"):
        load_genes(path, {"ref": 500, "mt": 500})


def test_budget_checked_during_projection():
    def expired():
        raise TimeoutError("budget")
    with pytest.raises(TimeoutError):
        project_genes({"ref": [gene()]}, [record()], check_deadline=expired)


# --- CDS projection and reading-frame assessment ---------------------------

from services.submission_genes import assess_cds, genetic_code, protein_cds, reverse_complement, translate  # noqa: E402

# A 60 bp ORF: ATG + 18 sense codons + TAA, split into two CDS segments.
ORF = "ATG" + "GCT" * 18 + "TAA"
assert len(ORF) == 60


def _write_fasta(path, sequence, name):
    path.write_text(f">{name}\n" + "\n".join(sequence[i:i + 25] for i in range(0, len(sequence), 25)) + "\n")
    return path


def _write_upload(tmp_path, sequence, name="upload"):
    return _write_fasta(tmp_path / "upload.fa", sequence, name)


def _write_reference(tmp_path, sequence, name="ref"):
    return _write_fasta(tmp_path / "ref.fa", sequence, name)


def _ref_with_orf(strand=1, orf=ORF):
    """Reference contig of 500 bp carrying the ORF at 101-160 (two CDS segments)."""
    return "C" * 100 + (orf if strand == 1 else reverse_complement(orf)) + "G" * 340


def cds_gene(strand=1, **extra):
    return {"id": 7, "name": "ORF1", "contig": "ref", "start": 101, "stop": 160, "strand": strand,
            "cds": [[101, 130], [131, 160]], "product": "test protein", **extra}


def assess(tmp_path, hits, reference_sequence, upload_sequence, upload_name="upload"):
    upload = _write_upload(tmp_path, upload_sequence, upload_name)
    reference = _write_reference(tmp_path, reference_sequence)
    return assess_cds(hits, upload, reference_fasta_path=reference)


def test_translate_uses_ncbi_genetic_codes():
    assert translate("ATGGCTTAA") == "MA*"
    assert translate("ATGGCNTAAG") == "MX*"  # trailing partial codon dropped, ambiguity is X
    assert translate("ATGTGATAA", 3) == "MW*"  # yeast mitochondrial: TGA is tryptophan
    assert "ATA" in genetic_code(3)[2]
    assert reverse_complement("ATGC") == "GCAT"
    with pytest.raises(ValueError, match="Unknown NCBI genetic code"):
        genetic_code(99)


@pytest.mark.parametrize("strand", [1, -1])
def test_identical_copy_has_an_intact_cds(tmp_path, strand):
    ref = _ref_with_orf(strand)
    hits, _ = project(cds_gene(strand), record("500=", query_end=500, target_end=500))
    assert hits[0]["cds"]["segments"] == [[101, 130], [131, 160]]
    assert hits[0]["cds"]["source"] == "reference_model"
    assert hits[0]["product"] == "test protein"

    histogram = assess(tmp_path, hits, ref, ref)

    assert hits[0]["cds"]["status"] == "intact"
    assert hits[0]["cds"]["length"] == 60
    assert hits[0]["cds"]["protein_length"] == 19
    assert hits[0]["cds"]["reference_start_codon"] == "ATG"
    assert histogram["intact"] == 1 and histogram["not_assessed"] == 0


def test_reverse_alignment_of_a_minus_strand_gene_is_read_forward(tmp_path):
    # Upload is the reverse complement of the whole reference contig, so the
    # minus-strand reference gene sits on the upload's plus strand.
    ref = _ref_with_orf(-1)
    hits, _ = project(cds_gene(-1), record("500=", query_end=500, target_end=500, strand="-"))
    assert hits[0]["strand"] == 1
    assert (hits[0]["start"], hits[0]["stop"]) == (341, 400)

    assess(tmp_path, hits, ref, reverse_complement(ref))

    assert hits[0]["cds"]["status"] == "intact"


def test_single_base_deletion_is_a_frameshift(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("120=1D379=", query_end=499, target_end=500))

    assess(tmp_path, hits, ref, ref[:120] + ref[121:])  # drop one base inside the ORF

    assert hits[0]["cds"]["status"] == "frameshift"
    assert hits[0]["cds"]["length"] == 59


def test_nonsense_substitution_is_a_premature_stop(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("112=3X385=", query_end=500, target_end=500))

    assess(tmp_path, hits, ref, ref[:112] + "TAA" + ref[115:])  # codon 5 GCT -> TAA

    assert hits[0]["cds"]["status"] == "premature_stop"
    assert hits[0]["cds"]["protein_length"] == 4


def test_changed_start_and_lost_stop_codons_are_reported(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("100=1X399=", query_end=500, target_end=500))
    # CTG is a formally permitted alternative start, but it is not what the
    # reference has: the initiation codon changed.
    assess(tmp_path, hits, ref, ref[:100] + "CTG" + ref[103:])
    assert hits[0]["cds"]["status"] == "missing_start"

    hits, _ = project(cds_gene(), record("157=2X341=", query_end=500, target_end=500))
    assess(tmp_path, hits, ref, ref[:157] + "TAC" + ref[160:])
    assert hits[0]["cds"]["status"] == "missing_stop"


def test_cds_segment_outside_the_alignment_is_partial(tmp_path):
    ref = _ref_with_orf()
    # A gene wide enough to keep 94% span coverage despite losing one exon.
    g = {**cds_gene(), "start": 1, "stop": 500}
    hits, _ = project(g, record("130=30D340=", query_end=470, target_end=500))
    assert hits[0]["cds"]["missing_segments"] == 1
    assert hits[0]["cds"]["segments"] == [[101, 130]]

    assess(tmp_path, hits, ref, ref[:130] + ref[160:])  # second CDS segment deleted entirely

    assert hits[0]["cds"]["status"] == "partial"


def test_mitochondrial_genes_use_their_own_code(tmp_path):
    # TGA is tryptophan in the yeast mitochondrial code (table 3) but a stop in
    # the standard code; the gene's transl_table decides.
    orf = "ATG" + "TGA" + "GCT" * 17 + "TAA"
    ref = _ref_with_orf(orf=orf)
    hits, _ = project(cds_gene(transl_table=3), record("500=", query_end=500, target_end=500))
    assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"]["status"] == "intact"

    # Without the table the reference itself fails validation: not the upload's fault.
    hits, _ = project(cds_gene(), record("500=", query_end=500, target_end=500))
    histogram = assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"]["status"] == "not_assessed"
    assert "internal stop" in hits[0]["cds"]["reason"]
    assert histogram["not_assessed"] == 1


def test_reference_models_that_do_not_translate_cleanly_are_not_assessed(tmp_path):
    ref = _ref_with_orf()
    # A 5'-partial model (NCBI partial CDS): no start codon at the model's first base.
    hits, _ = project({**cds_gene(), "cds": [[104, 130], [131, 160]]}, record("500=", query_end=500, target_end=500))
    assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"]["status"] == "not_assessed"
    assert "start codon" in hits[0]["cds"]["reason"]

    # A model whose length is not a codon multiple (merged ribosomal slippage).
    hits, _ = project({**cds_gene(), "cds": [[101, 132]]}, record("500=", query_end=500, target_end=500))
    assess(tmp_path, hits, ref, ref)
    assert "codon multiple" in hits[0]["cds"]["reason"]

    # Without a reference sequence nothing from a reference model can be checked.
    hits, _ = project(cds_gene(), record("500=", query_end=500, target_end=500))
    assess_cds(hits, _write_upload(tmp_path, ref))
    assert hits[0]["cds"] == {**hits[0]["cds"], "status": "not_assessed", "reason": "reference sequence unavailable"}


def test_protein_alignment_supplies_the_cds_when_the_reference_has_none(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(gene(1, 500), record("500=", query_end=500, target_end=500))
    # As merge_evidence would attach it from an agreeing miniprot placement.
    hits[0]["cds"] = protein_cds({"cds": [[101, 130], [131, 160]], "coverage": 1.0})
    assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"]["status"] == "intact"

    # A protein alignment that does not reach both ends cannot vouch for the frame ends.
    hits[0]["cds"] = protein_cds({"cds": [[101, 130], [131, 157]], "coverage": 0.95})
    assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"]["status"] == "partial"


def test_unusable_reference_model_falls_back_to_an_agreeing_protein_alignment(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project({**cds_gene(), "cds": [[104, 130], [131, 160]]}, record("500=", query_end=500, target_end=500))
    hits[0]["protein"] = {"agrees_with_nucleotide": True, "cds": [[101, 130], [131, 160]], "coverage": 1.0}
    assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"]["status"] == "intact"
    assert hits[0]["cds"]["source"] == "protein_alignment"
    assert "start codon" in hits[0]["cds"]["reference_model_note"]


def _agreeing_protein(cds=((101, 130), (131, 160)), **extra):
    return {"agrees_with_nucleotide": True, "cds": [list(segment) for segment in cds], "coverage": 1.0,
            "frameshifts": 0, "stop_codons": 0, **extra}


def test_a_frameshift_only_the_alignment_made_gives_way_to_an_intact_protein_model(tmp_path):
    # The upload is the reference, but the alignment puts a deletion and an
    # insertion in the CDS, as a divergent alignment can around an exon end.
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("120=1D1I379=", query_end=500, target_end=500))
    hits[0]["protein"] = _agreeing_protein()

    histogram = assess(tmp_path, hits, ref, ref)

    cds = hits[0]["cds"]
    assert (cds["status"], cds["source"]) == ("intact", "protein_alignment")
    assert cds["segments"] == [[101, 130], [131, 160]]
    assert cds["reference_start_codon"] == "ATG" and cds["reference_length"] == 60
    assert cds["projected_model"]["status"] == "frameshift"
    assert cds["projected_model"]["assessment"]["local_frameshift_events"] == 2
    assert histogram["intact"] == 1 and histogram["frameshift"] == 0


def test_a_real_frameshift_or_stop_is_not_explained_away(tmp_path):
    ref = _ref_with_orf()
    # One base really is missing; miniprot reports the frameshift too.
    hits, _ = project(cds_gene(), record("120=1D379=", query_end=499, target_end=500))
    hits[0]["protein"] = _agreeing_protein(((101, 159),), frameshifts=1)
    assess(tmp_path, hits, ref, ref[:120] + ref[121:])
    assert (hits[0]["cds"]["status"], hits[0]["cds"]["source"]) == ("frameshift", "reference_model")
    assert "projected_model" not in hits[0]["cds"]

    # A real stop codon is read off the upload, whatever miniprot counted.
    hits, _ = project(cds_gene(), record("112=3X385=", query_end=500, target_end=500))
    hits[0]["protein"] = _agreeing_protein()
    assess(tmp_path, hits, ref, ref[:112] + "TAA" + ref[115:])
    assert (hits[0]["cds"]["status"], hits[0]["cds"]["source"]) == ("premature_stop", "reference_model")


def test_only_an_agreeing_protein_model_can_replace_the_projection(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("120=1D1I379=", query_end=500, target_end=500))
    hits[0]["protein"] = _agreeing_protein(agrees_with_nucleotide=False)
    assess(tmp_path, hits, ref, ref)
    assert (hits[0]["cds"]["status"], hits[0]["cds"]["source"]) == ("frameshift", "reference_model")


def test_the_proteins_of_intact_genes_are_collected_in_the_same_pass(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("500=", query_end=500, target_end=500))
    broken, _ = project({**cds_gene(), "id": 8}, record("120=1D379=", query_end=499, target_end=500))
    proteins = {}
    assess_cds(hits, _write_upload(tmp_path, ref), reference_fasta_path=_write_reference(tmp_path, ref),
               proteins=proteins)
    assert proteins == {7: "M" + "A" * 18}
    proteins = {}
    assess_cds(broken, _write_upload(tmp_path, ref[:120] + ref[121:]), reference_fasta_path=_write_reference(tmp_path, ref),
               proteins=proteins)
    assert proteins == {}


def test_genes_without_a_coding_model_are_not_assessed(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project_genes({"ref": [gene(1, 50)]}, [record("500=", query_end=500, target_end=500)])
    histogram = assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"] == {"status": "not_assessed"}
    assert histogram["not_assessed"] == 1


def test_cds_must_lie_inside_the_gene_and_use_a_known_code(tmp_path):
    with pytest.raises(ValueError, match="Invalid reference CDS"):
        load_genes_from(tmp_path, {**cds_gene(), "cds": [[90, 130]]})
    with pytest.raises(ValueError, match="Unknown NCBI genetic code"):
        load_genes_from(tmp_path, cds_gene(transl_table=99))
    genes, total, _ = load_genes_from(tmp_path, {**cds_gene(), "cds": [[131, 160], [101, 130]]})
    assert genes["ref"][0]["cds"] == [[101, 130], [131, 160]]  # normalised to ascending order


def load_genes_from(tmp_path, g):
    path = tmp_path / "genes.jsonl"
    path.write_text(json.dumps(g))
    return load_genes(path, {"ref": 500})


def test_assessment_fails_when_the_upload_lost_a_contig(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("500=", query_end=500, target_end=500))
    with pytest.raises(ValueError, match="no longer contains"):
        assess(tmp_path, hits, ref, ref, upload_name="renamed")


def test_ambiguous_coding_bases_never_pass_as_intact(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("500=", query_end=500, target_end=500))
    assess(tmp_path, hits, ref, ref[:112] + "NNN" + ref[115:])
    assert hits[0]["cds"]["status"] == "sequence_uncertain"
    assert hits[0]["cds"]["assessment"]["ambiguous_bases"] == 3


def test_compensating_local_frameshifts_remain_visible(tmp_path):
    ref = _ref_with_orf()
    hits, _ = project(cds_gene(), record("112=1I12=1D375=", query_end=500, target_end=500))
    assess(tmp_path, hits, ref, ref[:112] + "A" + ref[112:124] + ref[125:])
    assert hits[0]["cds"]["length"] == 60
    assert hits[0]["cds"]["status"] == "frameshift"
    assert hits[0]["cds"]["assessment"]["local_frameshift_events"] == 2


def test_ambiguous_reference_model_is_not_validated(tmp_path):
    ref = _ref_with_orf()
    ref = ref[:112] + "NNN" + ref[115:]
    hits, _ = project(cds_gene(), record("500=", query_end=500, target_end=500))
    assess(tmp_path, hits, ref, ref)
    assert hits[0]["cds"]["status"] == "not_assessed"
    assert "ambiguous" in hits[0]["cds"]["reason"]
