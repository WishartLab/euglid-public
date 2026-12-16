"""GFF3 feature-graph parsing.

The rules exercised here come from `docs/NCBI_REFERENCE_DATA.md`: percent
decoding, ID/Parent relationships, multipart features sharing one ID, transcript
types beyond mRNA, and unknown seqids being counted rather than dropped
silently.
"""
from __future__ import annotations

import gzip
import textwrap

import pytest

from services.GFF3GeneStructures import (
    ParseStats,
    iter_gene_structures,
    parse_attributes,
    parse_multi_attribute,
    _merge_ranges,
    _subtract_ranges,
)


def write_gff(tmp_path, body: str, name: str = "genomic.gff") -> str:
    path = tmp_path / name
    path.write_text("##gff-version 3\n" + textwrap.dedent(body).lstrip())
    return str(path)


def collect(path, **kwargs):
    # Own the stats object so the counts are readable even when the parse yields
    # no records at all.
    stats = ParseStats()
    records = [rec for rec, _ in iter_gene_structures(path, stats=stats, **kwargs)]
    return records, stats


# ---------------------------------------------------------------------------
# Attribute parsing
# ---------------------------------------------------------------------------

def test_percent_encoded_separators_do_not_split_attributes():
    # A Note containing an escaped semicolon and comma must survive intact —
    # splitting blindly on `;` or `,` is exactly the bug this guards.
    raw = "ID=cds-1;Note=v-SNARE%3B involved in fusion%2C endocytosis;gbkey=CDS"
    attrs = parse_attributes(raw)

    assert attrs["ID"] == "cds-1"
    assert attrs["Note"] == "v-SNARE; involved in fusion, endocytosis"
    assert attrs["gbkey"] == "CDS"


def test_equals_inside_a_value_is_kept():
    attrs = parse_attributes("ID=x;experiment=EXISTENCE:direct assay=yes")
    assert attrs["experiment"] == "EXISTENCE:direct assay=yes"


def test_multi_value_attributes_split_before_decoding():
    # The comma separating Dbxref entries is real; an escaped %2C inside one
    # entry is part of that entry.
    assert parse_multi_attribute("GeneID:851203,SGD:S000000028") == [
        "GeneID:851203", "SGD:S000000028",
    ]
    assert parse_multi_attribute("a%2Cb,c") == [ "a,b", "c" ]


def test_blank_and_malformed_chunks_are_ignored():
    assert parse_attributes("") == {}
    assert parse_attributes("novalue;ID=x") == {"ID": "x"}


# ---------------------------------------------------------------------------
# Range helpers
# ---------------------------------------------------------------------------

def test_merge_ranges_sorts_and_unions_overlaps():
    # Multipart CDS rows sharing one ID may overlap (ribosomal slippage), and
    # exon rows can arrive out of order.
    assert _merge_ranges([[300, 400], [100, 200]]) == [[100, 200], [300, 400]]
    assert _merge_ranges([[100, 200], [150, 250]]) == [[100, 250]]
    # Adjacent ranges are one block: there is no intron between them.
    assert _merge_ranges([[100, 200], [201, 300]]) == [[100, 300]]
    assert _merge_ranges([]) == []


def test_subtract_ranges_derives_utrs():
    exons = [[100, 200], [300, 400]]
    cds = [[150, 200], [300, 350]]
    assert _subtract_ranges(exons, cds) == [[100, 149], [351, 400]]


def test_subtract_ranges_with_no_cds_returns_the_exons():
    assert _subtract_ranges([[1, 10]], []) == [[1, 10]]


# ---------------------------------------------------------------------------
# Feature graph
# ---------------------------------------------------------------------------

MULTI_EXON = """
    NC_1\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene-A;Dbxref=GeneID:111;Name=SNC1;gene=SNC1;gene_biotype=protein_coding;locus_tag=YAL030W
    NC_1\tRefSeq\tmRNA\t100\t500\t.\t+\t.\tID=rna-A1;Parent=gene-A;product=SNAP receptor;transcript_id=NM_1.1
    NC_1\tRefSeq\texon\t100\t200\t.\t+\t.\tID=exon-A1-1;Parent=rna-A1
    NC_1\tRefSeq\texon\t300\t500\t.\t+\t.\tID=exon-A1-2;Parent=rna-A1
    NC_1\tRefSeq\tCDS\t150\t200\t.\t+\t0\tID=cds-A1;Parent=rna-A1;protein_id=NP_1.1
    NC_1\tRefSeq\tCDS\t300\t450\t.\t+\t1\tID=cds-A1;Parent=rna-A1;protein_id=NP_1.1
"""


def test_builds_exon_and_cds_structure_from_the_graph(tmp_path):
    records, stats = collect(write_gff(tmp_path, MULTI_EXON))

    assert len(records) == 1
    rec = records[0]
    assert rec["exons"] == [[100, 200], [300, 500]]
    assert rec["cds"] == [[150, 200], [300, 450]]
    assert rec["exon_count"] == 2
    assert rec["start"] == 100 and rec["stop"] == 500
    assert rec["transcript_accession"] == "NM_1.1"
    assert rec["protein_accession"] == "NP_1.1"
    assert rec["ncbi_gene_id"] == "111"
    assert rec["gene_symbol"] == "SNC1"
    assert rec["locus_tag"] == "YAL030W"
    assert rec["is_representative"] is True
    assert stats.genes == 1 and stats.transcripts == 1
    assert stats.exons == 2 and stats.cds_rows == 2


def test_cds_phases_are_retained_in_row_order(tmp_path):
    rec = collect(write_gff(tmp_path, MULTI_EXON))[0][0]
    assert rec["cds_phases"] == [0, 1]


def test_transl_table_comes_from_the_cds_rows(tmp_path):
    # Nuclear CDS rows usually omit it: None means "standard code".
    assert collect(write_gff(tmp_path, MULTI_EXON))[0][0]["transl_table"] is None
    mito = MULTI_EXON.replace("protein_id=NP_1.1", "protein_id=NP_1.1;transl_table=2")
    assert collect(write_gff(tmp_path, mito))[0][0]["transl_table"] == 2
    # CDS rows that precede their transcript row keep it too.
    lines = mito.strip("\n").split("\n")
    reordered = "\n".join([lines[0]] + lines[2:] + [lines[1]]) + "\n"
    assert collect(write_gff(tmp_path, reordered))[0][0]["transl_table"] == 2


def test_utrs_are_derived_and_oriented_by_strand(tmp_path):
    rec = collect(write_gff(tmp_path, MULTI_EXON))[0][0]
    # Plus strand: the 5' UTR precedes the CDS start.
    assert rec["utr5"] == [[100, 149]]
    assert rec["utr3"] == [[451, 500]]
    assert rec["coding_start"] == 150
    assert rec["coding_stop"] == 450


def test_minus_strand_swaps_the_utr_ends(tmp_path):
    gff = write_gff(tmp_path, MULTI_EXON.replace("\t+\t", "\t-\t"))
    rec = collect(gff)[0][0]
    assert rec["orientation"] == "minus"
    assert rec["utr5"] == [[451, 500]]
    assert rec["utr3"] == [[100, 149]]


def test_non_mrna_transcript_types_are_parsed(tmp_path):
    # NCBI uses tRNA/ncRNA/transcript/antisense_RNA/telomerase_RNA and more; the
    # parser must not require an mRNA row.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-T;Dbxref=GeneID:222;gene_biotype=tRNA;locus_tag=t1
        NC_1\tRefSeq\ttRNA\t10\t90\t.\t+\t.\tID=rna-T1;Parent=gene-T;product=tRNA-Ala
        NC_1\tRefSeq\texon\t10\t40\t.\t+\t.\tID=e1;Parent=rna-T1
        NC_1\tRefSeq\texon\t60\t90\t.\t+\t.\tID=e2;Parent=rna-T1
    """)
    rec = collect(gff)[0][0]

    assert rec["feature_type"] == "tRNA"
    assert rec["gene_biotype"] == "tRNA"
    assert rec["exons"] == [[10, 40], [60, 90]]
    assert rec["cds"] == []
    # No CDS means no UTRs to derive, not empty-but-wrong ranges.
    assert rec["utr5"] == [] and rec["utr3"] == []


def test_exons_parented_directly_to_a_gene_become_one_implicit_transcript(tmp_path):
    # Real case: the yeast mitochondrial 21S rRNA. Both exons point at the gene,
    # and they must land on a single synthesized transcript.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-R;Dbxref=GeneID:333;Name=21S_RRNA;gene_biotype=rRNA;locus_tag=Q0158
        NC_1\tRefSeq\texon\t100\t300\t.\t+\t.\tID=e1;Parent=gene-R
        NC_1\tRefSeq\texon\t700\t900\t.\t+\t.\tID=e2;Parent=gene-R
    """)
    records, stats = collect(gff)

    assert len(records) == 1
    assert records[0]["exons"] == [[100, 300], [700, 900]]
    assert records[0]["implicit_transcript"] is True
    assert stats.implicit_transcripts == 1


def test_pseudogene_rows_are_gene_level(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tpseudogene\t10\t90\t.\t+\t.\tID=gene-P;Dbxref=GeneID:444;gene_biotype=pseudogene;locus_tag=p1
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-P1;Parent=gene-P;pseudo=true
        NC_1\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e1;Parent=rna-P1;pseudo=true
    """)
    rec = collect(gff)[0][0]

    assert rec["pseudo"] is True
    assert rec["gene_biotype"] == "pseudogene"


def test_a_transcript_with_no_exon_rows_falls_back_to_its_cds(tmp_path):
    # NCBI omits the exon row for some single-exon models.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\tCDS\t20\t80\t.\t+\t0\tID=cds-A;Parent=rna-A
    """)
    records, _ = collect(gff)

    assert len(records) == 1
    assert records[0]["exons"] == [[20, 80]]


def test_a_row_with_a_gene_parent_but_no_exon_or_cds_is_not_a_transcript(tmp_path):
    # RefSeq parents regulatory features to genes: human GRCh38 has three
    # `enhancer` rows under gene-IGH. They carry no structure, so filing them as
    # transcripts would put an enhancer in the transcripts table.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t9000\t.\t+\t.\tID=gene-IGH;Dbxref=GeneID:3492;Name=IGH;gene_biotype=C_region
        NC_1\tRefSeq\tenhancer\t200\t300\t.\t+\t.\tID=id-IGH;Parent=gene-IGH
        NC_1\tRefSeq\tenhancer\t400\t500\t.\t+\t.\tID=id-IGH-2;Parent=gene-IGH
        NC_1\tRefSeq\tmRNA\t1000\t2000\t.\t+\t.\tID=rna-real;Parent=gene-IGH;transcript_id=NM_real.1
        NC_1\tRefSeq\texon\t1000\t2000\t.\t+\t.\tID=e1;Parent=rna-real
    """)
    records, stats = collect(gff)

    assert len(records) == 1
    assert records[0]["transcript_accession"] == "NM_real.1"
    assert stats.structureless_rows == 2
    # The real transcript is still the gene's representative.
    assert records[0]["is_representative"] is True


def test_a_gene_whose_only_children_are_structureless_yields_nothing(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t9000\t.\t+\t.\tID=gene-X;Dbxref=GeneID:1;gene_biotype=other
        NC_1\tRefSeq\tenhancer\t200\t300\t.\t+\t.\tID=id-1;Parent=gene-X
    """)
    records, stats = collect(gff)

    assert records == []
    assert stats.structureless_rows == 1


def test_multiple_isoforms_pick_one_representative_by_longest_cds(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t100\t400\t.\t+\t.\tID=rna-short;Parent=gene-A;transcript_id=NM_short.1
        NC_1\tRefSeq\texon\t100\t400\t.\t+\t.\tID=e1;Parent=rna-short
        NC_1\tRefSeq\tCDS\t100\t400\t.\t+\t0\tID=c1;Parent=rna-short
        NC_1\tRefSeq\tmRNA\t100\t900\t.\t+\t.\tID=rna-long;Parent=gene-A;transcript_id=NM_long.1
        NC_1\tRefSeq\texon\t100\t900\t.\t+\t.\tID=e2;Parent=rna-long
        NC_1\tRefSeq\tCDS\t100\t900\t.\t+\t0\tID=c2;Parent=rna-long
    """)
    records, _ = collect(gff)

    assert len(records) == 2
    representative = [r for r in records if r["is_representative"]]
    assert len(representative) == 1
    assert representative[0]["transcript_accession"] == "NM_long.1"


def test_mane_select_wins_over_a_longer_cds(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t100\t400\t.\t+\t.\tID=rna-mane;Parent=gene-A;transcript_id=NM_mane.1;tag=MANE Select
        NC_1\tRefSeq\texon\t100\t400\t.\t+\t.\tID=e1;Parent=rna-mane
        NC_1\tRefSeq\tCDS\t100\t400\t.\t+\t0\tID=c1;Parent=rna-mane
        NC_1\tRefSeq\tmRNA\t100\t900\t.\t+\t.\tID=rna-long;Parent=gene-A;transcript_id=NM_long.1
        NC_1\tRefSeq\texon\t100\t900\t.\t+\t.\tID=e2;Parent=rna-long
        NC_1\tRefSeq\tCDS\t100\t900\t.\t+\t0\tID=c2;Parent=rna-long
    """)
    records, _ = collect(gff)
    representative = [r for r in records if r["is_representative"]]

    assert len(representative) == 1
    assert representative[0]["transcript_accession"] == "NM_mane.1"


# MANE Select from MANE's own release, ahead of the GFF3's tags: GRCh38's GFF3
# leaves the tag off where the genome differs from the transcript (CASP8AP2's
# MANE transcript "has 1 substitution and aligns at 99% coverage").
UNTAGGED_MANE = """
    NC_1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-A;Dbxref=GeneID:9994;gene_biotype=protein_coding
    NC_1\tRefSeq\tmRNA\t100\t400\t.\t+\t.\tID=rna-mane;Parent=gene-A;transcript_id=NM_001137667.2;partial=true
    NC_1\tRefSeq\texon\t100\t400\t.\t+\t.\tID=e1;Parent=rna-mane
    NC_1\tRefSeq\tCDS\t100\t400\t.\t+\t0\tID=c1;Parent=rna-mane
    NC_1\tRefSeq\tmRNA\t100\t900\t.\t+\t.\tID=rna-long;Parent=gene-A;transcript_id=NM_012115.4;tag=RefSeq Select
    NC_1\tRefSeq\texon\t100\t900\t.\t+\t.\tID=e2;Parent=rna-long
    NC_1\tRefSeq\tCDS\t100\t900\t.\t+\t0\tID=c2;Parent=rna-long
    NC_1\tRefSeq\tgene\t2000\t2900\t.\t+\t.\tID=gene-B;Dbxref=GeneID:2;gene_biotype=protein_coding
    NC_1\tRefSeq\tmRNA\t2000\t2900\t.\t+\t.\tID=rna-B;Parent=gene-B;transcript_id=NM_b.1;tag=MANE Select
    NC_1\tRefSeq\texon\t2000\t2900\t.\t+\t.\tID=e3;Parent=rna-B
    NC_1\tRefSeq\tCDS\t2000\t2900\t.\t+\t0\tID=c3;Parent=rna-B
"""


def representatives(records):
    return {r["ncbi_gene_id"]: r["transcript_accession"] for r in records if r["is_representative"]}


def test_a_preferred_transcript_wins_over_the_tags_and_the_longer_cds(tmp_path):
    # Versions are ignored: the summary's NM_001137667.3 is the GFF3's .2.
    records, stats = collect(write_gff(tmp_path, UNTAGGED_MANE),
                             preferred_transcripts={"9994": "NM_001137667.3", "2": "NM_b.1"})

    assert representatives(records) == {"9994": "NM_001137667.2", "2": "NM_b.1"}
    # Counted only where the GFF3 had not tagged it MANE Select.
    assert stats.preferred_untagged == 1
    assert stats.as_dict()["preferred_untagged"] == 1


def test_without_a_preference_the_tags_decide_as_before(tmp_path):
    records, stats = collect(write_gff(tmp_path, UNTAGGED_MANE))

    assert representatives(records) == {"9994": "NM_012115.4", "2": "NM_b.1"}
    assert stats.preferred_untagged == 0


def test_a_preferred_transcript_the_gene_does_not_have_falls_back_to_the_tags(tmp_path):
    # chrY's copy of a pseudoautosomal gene shares the GeneID but not MANE's
    # transcript, which is annotated on chrX only.
    records, stats = collect(write_gff(tmp_path, UNTAGGED_MANE),
                             preferred_transcripts={"9994": "NM_999999.1"})

    assert representatives(records)["9994"] == "NM_012115.4"
    assert stats.preferred_untagged == 0


def test_unknown_seqids_are_counted_not_silently_dropped(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e1;Parent=rna-A
        NW_SCAFFOLD\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-B;Dbxref=GeneID:2;gene_biotype=protein_coding
        NW_SCAFFOLD\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-B;Parent=gene-B
        NW_SCAFFOLD\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e2;Parent=rna-B
    """)
    records, stats = collect(gff, valid_seqids=["NC_1"])

    assert [r["chromosome_accession"] for r in records] == ["NC_1"]
    assert stats.unknown_seqids == {"NW_SCAFFOLD": 3}


def test_malformed_and_orphan_rows_are_counted(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e1;Parent=rna-A
        NC_1\ttoo\tfew\tcolumns
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-orphan;Parent=gene-MISSING
        NC_1\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e2;Parent=rna-MISSING
    """)
    _, stats = collect(gff)

    assert stats.malformed_lines == 1
    assert stats.orphan_transcripts == 1
    assert stats.orphan_parts == 1


def test_non_genic_feature_types_are_skipped_without_being_flagged(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tregion\t1\t1000\t.\t+\t.\tID=NC_1:1..1000;Name=I
        NC_1\tRefSeq\tcentromere\t400\t450\t.\t+\t.\tID=id-1
        NC_1\tRefSeq\tlong_terminal_repeat\t500\t600\t.\t+\t.\tID=id-2
        NC_1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e1;Parent=rna-A
    """)
    records, stats = collect(gff)

    assert len(records) == 1
    assert stats.orphan_transcripts == 0
    assert stats.malformed_lines == 0


def test_parts_arriving_before_their_transcript_are_still_attached(tmp_path):
    # Not the NCBI ordering, but a valid GFF3: the parser buffers early parts.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\texon\t100\t200\t.\t+\t.\tID=e1;Parent=rna-A
        NC_1\tRefSeq\texon\t300\t500\t.\t+\t.\tID=e2;Parent=rna-A
        NC_1\tRefSeq\tmRNA\t100\t500\t.\t+\t.\tID=rna-A;Parent=gene-A
    """)
    records, stats = collect(gff)

    assert records[0]["exons"] == [[100, 200], [300, 500]]
    assert stats.orphan_parts == 0


def test_contigs_are_flushed_independently(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e1;Parent=rna-A
        NC_2\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-B;Dbxref=GeneID:2;gene_biotype=protein_coding
        NC_2\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-B;Parent=gene-B
        NC_2\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e2;Parent=rna-B
    """)
    records, stats = collect(gff)

    assert [r["chromosome_accession"] for r in records] == ["NC_1", "NC_2"]
    assert stats.reopened_contigs == 0


def test_interleaved_seqids_are_reported_and_still_parsed(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e1;Parent=rna-A
        NC_2\tRefSeq\tgene\t10\t90\t.\t+\t.\tID=gene-B;Dbxref=GeneID:2;gene_biotype=protein_coding
        NC_2\tRefSeq\tmRNA\t10\t90\t.\t+\t.\tID=rna-B;Parent=gene-B
        NC_2\tRefSeq\texon\t10\t90\t.\t+\t.\tID=e2;Parent=rna-B
        NC_1\tRefSeq\tgene\t200\t290\t.\t+\t.\tID=gene-C;Dbxref=GeneID:3;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t200\t290\t.\t+\t.\tID=rna-C;Parent=gene-C
        NC_1\tRefSeq\texon\t200\t290\t.\t+\t.\tID=e3;Parent=rna-C
    """)
    records, stats = collect(gff)

    assert stats.reopened_contigs == 1
    assert sorted(r["ncbi_gene_id"] for r in records) == ["1", "2", "3"]


def test_reversed_coordinates_are_normalised(tmp_path):
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t90\t10\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t90\t10\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t90\t10\t.\t+\t.\tID=e1;Parent=rna-A
    """)
    rec = collect(gff)[0][0]
    assert rec["exons"] == [[10, 90]]


def test_gzipped_gff_is_read(tmp_path):
    path = tmp_path / "genomic.gff.gz"
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write("##gff-version 3\n" + textwrap.dedent(MULTI_EXON).lstrip())

    records, _ = collect(str(path))
    assert records[0]["exons"] == [[100, 200], [300, 500]]


def test_exon_locations_are_ascending_and_non_overlapping(tmp_path):
    # CGView draws `locations` in order and derives intron connectors from the
    # gaps, so this invariant is what keeps the render correct.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t100\t900\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t700\t900\t.\t+\t.\tID=e3;Parent=rna-A
        NC_1\tRefSeq\texon\t100\t200\t.\t+\t.\tID=e1;Parent=rna-A
        NC_1\tRefSeq\texon\t400\t500\t.\t+\t.\tID=e2;Parent=rna-A
    """)
    exons = collect(gff)[0][0]["exons"]

    assert exons == [[100, 200], [400, 500], [700, 900]]
    assert all(a <= b for a, b in exons)
    assert all(exons[i][1] < exons[i + 1][0] for i in range(len(exons) - 1))


def test_a_transcript_parented_to_another_transcript_resolves_to_the_gene(tmp_path):
    # NCBI nests mature products inside a primary transcript:
    #   gene -> primary_transcript -> miRNA -> exon
    # The miRNA's Parent is an `rna-` id, not a gene, so resolving only gene
    # parents dropped the whole miRNA layer and its exons as orphans.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tgene\t100\t300\t.\t+\t.\tID=gene-M;Dbxref=GeneID:999;Name=mir-1;gene_biotype=miRNA;locus_tag=m1
        NC_1\tRefSeq\tprimary_transcript\t100\t300\t.\t+\t.\tID=rna-NR_1.1;Parent=gene-M;transcript_id=NR_1.1
        NC_1\tRefSeq\texon\t100\t300\t.\t+\t.\tID=e0;Parent=rna-NR_1.1
        NC_1\tRefSeq\tmiRNA\t120\t141\t.\t+\t.\tID=rna-mature;Parent=rna-NR_1.1;product=mir-1-5p
        NC_1\tRefSeq\texon\t120\t141\t.\t+\t.\tID=e1;Parent=rna-mature
    """)
    records, stats = collect(gff)

    assert stats.orphan_transcripts == 0
    assert stats.orphan_parts == 0
    # Both the primary transcript and the mature miRNA belong to the gene.
    assert len(records) == 2
    assert {r["feature_type"] for r in records} == {"primary_transcript", "miRNA"}
    assert all(r["ncbi_gene_id"] == "999" for r in records)
    mature = next(r for r in records if r["feature_type"] == "miRNA")
    assert mature["exons"] == [[120, 141]]


def test_a_row_with_no_parent_is_non_genic_not_an_orphan(tmp_path):
    # There is no gene to attach structure to, and the viewer matches features
    # by gene identity, so a parentless row is skipped and counted separately.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tmRNA\t100\t300\t.\t+\t.\tID=rna-loose;transcript_id=NM_loose.1
    """)
    records, stats = collect(gff)

    assert records == []
    assert stats.non_genic_rows == 1
    assert stats.orphan_transcripts == 0


def test_an_exon_with_no_parent_is_non_genic_not_an_orphan(tmp_path):
    # RefSeq carries standalone exon features on some organelle genomes: the
    # Arabidopsis mitochondrion (NC_037304.1) has one with no Parent at all.
    # It belongs to no gene model, so it is not a broken one.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\texon\t82935\t83321\t.\t-\t.\tID=id-NC_1:82935..83321-1;exon_number=1;gbkey=exon
        NC_1\tRefSeq\tCDS\t82935\t83321\t.\t-\t0\tID=cds-loose
        NC_1\tRefSeq\tgene\t1000\t1500\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t1000\t1500\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t1000\t1500\t.\t+\t.\tID=e1;Parent=rna-A
    """)
    records, stats = collect(gff)

    assert len(records) == 1
    assert stats.orphan_parts == 0
    assert stats.non_genic_rows == 2


def test_refseq_functional_elements_do_not_register_as_orphans(tmp_path):
    # Human GRCh38 carries ~290k of these. Counting them as orphan transcripts
    # buried the real anomalies under a number larger than the transcript count.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tbiological_region\t10\t90\t.\t+\t.\tID=id-1;Name=x
        NC_1\tRefSeq\tenhancer\t100\t200\t.\t+\t.\tID=id-2
        NC_1\tRefSeq\tsilencer\t300\t400\t.\t+\t.\tID=id-3
        NC_1\tRefSeq\tpromoter\t500\t600\t.\t+\t.\tID=id-4
        NC_1\tRefSeq\tprotein_binding_site\t700\t800\t.\t+\t.\tID=id-5
        NC_1\tRefSeq\tgene\t1000\t1500\t.\t+\t.\tID=gene-A;Dbxref=GeneID:1;gene_biotype=protein_coding
        NC_1\tRefSeq\tmRNA\t1000\t1500\t.\t+\t.\tID=rna-A;Parent=gene-A
        NC_1\tRefSeq\texon\t1000\t1500\t.\t+\t.\tID=e1;Parent=rna-A
    """)
    records, stats = collect(gff)

    assert len(records) == 1
    assert stats.orphan_transcripts == 0
    assert stats.non_genic_rows == 5


def test_an_unresolvable_parent_is_still_a_real_orphan(tmp_path):
    # This is the case worth alerting on: the row claims a parent we never saw.
    gff = write_gff(tmp_path, """
        NC_1\tRefSeq\tmRNA\t100\t300\t.\t+\t.\tID=rna-x;Parent=gene-MISSING
    """)
    records, stats = collect(gff)

    assert records == []
    assert stats.orphan_transcripts == 1
    assert stats.non_genic_rows == 0
