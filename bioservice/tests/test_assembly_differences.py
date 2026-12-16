"""Candidate assembly differences from alignment order, strand and overlap."""
from services.assembly_differences import difference_summary, find_differences, write_bedpe
from tools.minimap2 import PafRecord

K = 1_000


def rec(q, q0, q1, strand, t, t0, t1, mapq=60):
    """A primary alignment in 0-based half-open coordinates, as PafRecord stores them 1-based."""
    return PafRecord(query_name=q, query_length=10_000 * K, query_start=q0 + 1, query_end=q1, strand=strand,
                     target_name=t, target_length=10_000 * K, target_start=t0 + 1, target_end=t1,
                     matches=t1 - t0, block_length=t1 - t0, mapq=mapq)


def kinds(rows):
    return sorted((row["type"], row["reference"]["sequence"], row["reference"]["start"], row["reference"]["end"])
                  for row in rows)


def test_an_inversion_in_place_is_one_row_and_explains_its_own_gap():
    rows = find_differences([rec("u", 0, 500 * K, "+", "chr1", 0, 500 * K),
                             rec("u", 500 * K, 700 * K, "-", "chr1", 500 * K, 700 * K),
                             rec("u", 700 * K, 1000 * K, "+", "chr1", 700 * K, 1000 * K)])
    assert kinds(rows) == [("inversion", "chr1", 500 * K, 700 * K)]
    assert rows[0]["orientation"] == "-" and rows[0]["evidence"] == "alignment strand"


def test_a_sequence_joining_two_chromosomes_reports_the_minor_part_as_a_translocation():
    rows = find_differences([rec("u", 0, 600 * K, "+", "chrII", 0, 600 * K),
                             rec("u", 600 * K, 984 * K, "+", "chrX", 400 * K, 784 * K)])
    assert kinds(rows) == [("translocation", "chrX", 400 * K, 784 * K)]
    assert "at an end of u, which otherwise aligns to chrII" in rows[0]["note"]


def test_one_moved_segment_split_into_several_alignments_is_one_event():
    rows = find_differences([rec("u", 0, 500 * K, "+", "chrXI", 0, 500 * K),
                             rec("u", 500 * K, 600 * K, "+", "chrVII", 20 * K, 120 * K),
                             rec("u", 605 * K, 700 * K, "+", "chrVII", 123 * K, 218 * K),
                             rec("u", 702 * K, 800 * K, "+", "chrVII", 220 * K, 318 * K),
                             rec("u", 900 * K, 950 * K, "+", "chrVII", 600 * K, 650 * K)])
    assert kinds(rows) == [("translocation", "chrVII", 20 * K, 318 * K), ("translocation", "chrVII", 600 * K, 650 * K)]
    merged = next(row for row in rows if row["reference"]["start"] == 20 * K)
    assert merged["alignments"] == 3 and merged["upload"] == {"sequence": "u", "start": 500 * K, "end": 800 * K}
    assert merged["size"] == 298 * K


def test_sequence_out_of_order_on_its_own_chromosome_is_a_translocation():
    rows = find_differences([rec("u", 0, 100 * K, "+", "chr1", 0, 100 * K),
                             rec("u", 100 * K, 200 * K, "+", "chr1", 300 * K, 400 * K),
                             rec("u", 200 * K, 400 * K, "+", "chr1", 100 * K, 300 * K)])
    assert kinds(rows) == [("translocation", "chr1", 300 * K, 400 * K)]
    assert rows[0]["note"] == "out of order within chr1"


def test_reference_covered_twice_is_one_duplication_against_the_shorter_copy():
    rows = find_differences([rec("hap1", 0, 50 * K, "+", "chr1", 0, 50 * K),
                             rec("hap2", 0, 30 * K, "+", "chr1", 10 * K, 40 * K)])
    assert kinds(rows) == [("duplication", "chr1", 10 * K, 40 * K)]
    assert rows[0]["upload"] == {"sequence": "hap2", "start": 0, "end": 30 * K}
    assert "alternative haplotypes" in rows[0]["note"]


def test_an_array_of_copies_of_one_stretch_is_one_duplication_with_its_count():
    # A satellite array: twenty 20 kb copies, one after another on contig "arr",
    # of a stretch the reference holds once. Pair by pair this was 210 rows.
    copies = [rec("arr", i * 20 * K, (i + 1) * 20 * K, "+", "chr1", 40 * K, 60 * K) for i in range(20)]
    rows = find_differences([rec("u", 0, 100 * K, "+", "chr1", 0, 100 * K), *copies])
    assert kinds(rows) == [("duplication", "chr1", 40 * K, 60 * K)]
    row = rows[0]
    assert row["upload"] == {"sequence": "arr", "start": 0, "end": 400 * K}
    assert (row["alignments"], row["size"]) == (20, 400 * K)
    assert row["note"].startswith("20 adjacent copies of this reference stretch")


def test_copies_apart_on_the_upload_or_the_reference_stay_separate_rows():
    rows = find_differences([rec("u", 0, 1000 * K, "+", "chr1", 0, 1000 * K),
                             rec("v", 0, 30 * K, "+", "chr1", 100 * K, 130 * K),
                             rec("v", 30 * K, 60 * K, "+", "chr1", 800 * K, 830 * K),
                             rec("v", 500 * K, 530 * K, "+", "chr1", 105 * K, 135 * K)])
    rows = [row for row in rows if row["type"] == "duplication"]
    assert kinds(rows) == [("duplication", "chr1", 100 * K, 130 * K), ("duplication", "chr1", 105 * K, 135 * K),
                           ("duplication", "chr1", 800 * K, 830 * K)]
    assert all(row["alignments"] == 1 for row in rows)


def test_one_part_of_the_upload_aligned_twice_is_not_a_duplication():
    # Overlapping alignments of overlapping upload stretches: one part, not two.
    rows = find_differences([rec("u", 0, 50 * K, "+", "chr1", 0, 50 * K),
                             rec("u", 35 * K, 80 * K, "+", "chr1", 30 * K, 75 * K)])
    assert [row for row in rows if row["type"] == "duplication"] == []


def test_net_gaps_between_collinear_alignments_are_indels_unless_another_alignment_explains_them():
    deletion = find_differences([rec("u", 0, 100 * K, "+", "chr1", 0, 100 * K),
                                 rec("u", 100 * K, 200 * K, "+", "chr1", 150 * K, 250 * K)])
    assert kinds(deletion) == [("deletion", "chr1", 100 * K, 150 * K)]
    assert deletion[0]["size"] == 50 * K
    insertion = find_differences([rec("u", 0, 100 * K, "+", "chr1", 0, 100 * K),
                                  rec("u", 140 * K, 240 * K, "+", "chr1", 100 * K, 200 * K)])
    assert kinds(insertion) == [("insertion", "chr1", 100 * K, 100 * K)]
    # A foreign block filling the gap is a translocation, not also an insertion.
    foreign = find_differences([rec("u", 0, 100 * K, "+", "chr1", 0, 100 * K),
                                rec("u", 100 * K, 150 * K, "+", "chr7", 0, 50 * K),
                                rec("u", 150 * K, 250 * K, "+", "chr1", 100 * K, 200 * K)])
    assert kinds(foreign) == [("translocation", "chr7", 0, 50 * K)]
    assert "the middle of u" in foreign[0]["note"]


def test_a_sequence_assembled_reverse_is_not_an_inversion_and_its_gaps_still_read_right():
    rows = find_differences([rec("u", 0, 100 * K, "-", "chr1", 400 * K, 500 * K),
                             rec("u", 100 * K, 300 * K, "-", "chr1", 100 * K, 300 * K)])
    assert kinds(rows) == [("deletion", "chr1", 300 * K, 400 * K)]


def test_repeats_and_short_alignments_are_not_evidence():
    rows = find_differences([rec("u", 0, 500 * K, "+", "chr1", 0, 500 * K),
                             rec("u", 500 * K, 520 * K, "+", "chr9", 0, 20 * K, mapq=3),
                             rec("u", 520 * K, 525 * K, "-", "chr1", 900 * K, 905 * K)])
    assert rows == []


def test_long_cigar_indels_are_reported_with_their_alignment_orientation():
    alignment = rec("u", 0, 400 * K, "+", "chr12", 0, 390 * K)
    repeat = rec("v", 0, 50 * K, "+", "chr3", 0, 50 * K, mapq=0)
    rows = find_differences([alignment], [(alignment, "D", 50 * K, 80 * K, 50 * K, 50 * K),
                                          (alignment, "I", 300 * K, 300 * K, 270 * K, 310 * K),
                                          (repeat, "D", 10 * K, 20 * K, 10 * K, 10 * K)])
    assert kinds(rows) == [("deletion", "chr12", 50 * K, 80 * K), ("insertion", "chr12", 300 * K, 300 * K)]
    assert [row["evidence"] for row in rows] == ["CIGAR", "CIGAR"]
    summary = difference_summary(rows)
    assert summary["counts"]["insertion"] == 1 and summary["bases"]["deletion"] == 30 * K
    assert summary["largest"][0]["size"] == 40 * K


def test_bedpe_puts_the_reference_first_and_keeps_every_row(tmp_path):
    rows = find_differences([rec("u", 0, 500 * K, "+", "chr1", 0, 500 * K),
                             rec("u", 500 * K, 700 * K, "-", "chr1", 500 * K, 700 * K)])
    path = tmp_path / "assembly_differences.bedpe"
    write_bedpe(path, rows)
    header, line = path.read_text().splitlines()
    assert header.startswith("#chrom1\tstart1\tend1\tchrom2\tstart2\tend2\tname\tscore\tstrand1\tstrand2")
    assert line.split("\t")[:12] == ["chr1", "500000", "700000", "u", "500000", "700000", "inversion_1", ".", "+", "-",
                                     "inversion", "200000"]
