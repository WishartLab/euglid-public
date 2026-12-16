"""The bulk FASTA record reader, array translation and GC windows against the
line-by-line and codon-by-codon code they replaced, on random input."""
import gzip
import random

import pytest

from services.assembly_scan import _lines_records, iter_records
from services.submission_genes import _translate_codons, translate
from services.submission_map import _window_counts, _window_counts_by_count, gc_readers

PIECES = ["ACGT", "acgtn", "NNNN", "RYKM", "ACGTACGTACGTACGT", " ", "\t", "", "X", "é", "*", "-"]


def random_fasta(rng):
    lines = []
    if rng.random() < 0.2:
        lines.append("".join(rng.choices(PIECES, k=3)))  # before any header
    for n in range(rng.randint(0, 6)):
        header = rng.choice([f">seq{n}", f">seq{n} a description", ">", "> ", f">seq{n}\tx", f">séq{n}"])
        lines.append(header)
        for _ in range(rng.randint(0, 5)):
            body = "".join(rng.choices(PIECES[:4] * 6 + PIECES[4:], k=rng.randint(0, 12)))
            if rng.random() < 0.15:
                body = " " + body + "\t"
            lines.append(body)
    endings = rng.choice(["\n", "\r\n", "\r", "mixed"])
    out = []
    for line in lines:
        out.append(line + (rng.choice(["\n", "\r\n", "\r"]) if endings == "mixed" else endings))
    text = "".join(out)
    if text and rng.random() < 0.3:
        text = text.rstrip("\r\n")  # no final line break
    return text


@pytest.mark.parametrize("compress", [False, True])
def test_records_read_in_bulk_match_reading_line_by_line(tmp_path, compress):
    rng = random.Random(f"records-{compress}")
    path = tmp_path / ("genome.fa.gz" if compress else "genome.fa")
    for trial in range(600):
        text = random_fasta(rng)
        data = text.encode("utf-8")
        path.write_bytes(gzip.compress(data) if compress else data)
        keep = rng.choice([lambda name: True, lambda name: name in {"seq1", "seq3", None}])
        expected = list(_lines_records(path, keep))
        for chunk in (1, 3, 7, 64, 1 << 20):
            assert list(iter_records(path, keep, chunk_bytes=chunk)) == expected, (trial, chunk, text)


def test_long_unwrapped_lines_are_joined_across_pieces(tmp_path):
    path = tmp_path / "long.fa"
    sequence = "ACGT" * 5000
    path.write_text(f">chr1\n{sequence}  \n>chr2\n{sequence}")
    assert list(iter_records(path, chunk_bytes=1000)) == list(_lines_records(path)) == \
        [("chr1", sequence), ("chr2", sequence)]


def test_translation_matches_codon_by_codon():
    rng = random.Random("translate")
    for table in (1, 2, 4, 11):
        for _ in range(400):
            cds = "".join(rng.choices("ACGT" * 8 + "NRYacgt", k=rng.randint(0, 300)))
            assert translate(cds, table) == _translate_codons(cds, table)
    assert translate("ATGé", 1) == _translate_codons("ATGé", 1)  # non-ASCII takes the old way


def test_gc_windows_match_counting_each_base():
    rng = random.Random("gc")
    for _ in range(300):
        sequence = "".join(rng.choices("ACGTNNRYacgt", k=rng.randint(0, 500)))
        window = rng.randint(1, 60)
        starts = range(0, len(sequence), window)
        assert _window_counts(sequence, window) == _window_counts_by_count(sequence, starts)
        counts = _window_counts(sequence, window)
        assert all(type(v) is int for column in counts for v in column)
    assert _window_counts("GCé", 2) == _window_counts_by_count("GCé", range(0, 3, 2))


def test_gc_reader_rows_are_unchanged():
    readers, windows, window = gc_readers({"a": 25_000, "b": 7})
    readers["a"]("GCAT" * 6_250)
    readers["b"]("GGNNNAT")
    assert windows["a"][0] == (0, min(25_000, window), 0.5)
    assert windows["b"] == [(0, 7, 0.5)]
