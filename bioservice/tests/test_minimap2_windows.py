"""Long query sequences mapped in overlapping windows and stitched back.

Real minimap2 runs are compared in docs/FASTA_PIPELINE.md; these tests pin the
bookkeeping: the window plan, exact cuts and joins on both strands, and the
fallback when a crossing alignment has no partner in the next window.
"""
import random

import pytest

from tools.minimap2_windows import Window, _hit, _split, _strip, plan_windows, stitch


def test_short_sequences_are_one_window_and_long_ones_overlap():
    windows = plan_windows({"short": 900, "long": 2500}, window=1000, overlap=200)
    assert [(w.source, w.start, w.end) for w in windows] == [
        ("short", 0, 900), ("long", 0, 1000), ("long", 800, 1800), ("long", 1600, 2500)]
    long = [w for w in windows if w.source == "long"]
    # each window answers for the query up to the middle of its overlaps
    assert [(w.keep_start, w.keep_end) for w in long] == [(0, 900), (900, 1700), (1700, 2500)]
    assert len({w.name for w in windows}) == 4
    with pytest.raises(ValueError):
        plan_windows({"x": 10}, window=100, overlap=100)


def _cigar(rng, length):
    """A random alignment path of ``length`` query bases: mostly matches, some
    mismatches and short indels, never an indel at either end."""
    ops, left = [], length
    while left > 0:
        n = min(left, rng.randint(20, 400))
        ops.append((n, "="))
        left -= n
        if left > 10:
            kind = rng.choice("XXID")
            k = rng.randint(1, 5)
            if kind in "XI":
                k = min(k, left - 5)
                left -= k
            ops.append((k, kind))
    return ops


def _row(name, qlen, qs, strand, ts, ops):
    q = sum(n for n, op in ops if op in "=XI")
    t = sum(n for n, op in ops if op in "=XD")
    matches = sum(n for n, op in ops if op == "=")
    cigar = "".join(f"{n}{op}" for n, op in ops)
    return [name, str(qlen), str(qs), str(qs + q), strand, "chr1", "10000000", str(ts), str(ts + t),
            str(matches), str(sum(n for n, _ in ops)), "60", "tp:A:P", f"cg:Z:{cigar}"]


def _window_view(row, window):
    """What minimap2 reports for ``row`` when it only sees ``window``: the part of
    the alignment inside it, in window coordinates."""
    h = _hit(list(row), Window("whole", "q", window.length, 0, window.length, 0, window.length, 0, 1))
    if h.qe <= window.start or h.qs >= window.end:
        return None
    if h.qs < window.start:
        h = _split(h, window.start, None)[1]
    if h is not None and h.qe > window.end:
        h = _split(h, window.end, None)[0]
    if h is None:
        return None
    ops = "".join(f"{n}{op}" for n, op in h.ops)
    return [window.name, str(window.end - window.start), str(h.qs - window.start), str(h.qe - window.start),
            h.strand, h.target, row[6], str(h.ts), str(h.te), "0", "0", "60", "tp:A:P", f"cg:Z:{ops}"]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_an_alignment_across_several_windows_comes_back_whole(tmp_path, strand):
    rng = random.Random(7 if strand == "+" else 8)
    qlen = 5000
    ops = _cigar(rng, 4600)
    whole = _row("q", qlen, 200, strand, 1000, ops)
    windows = plan_windows({"q": qlen}, window=1200, overlap=300)
    assert sum(w.count > 1 for w in windows) == len(windows) > 3

    raw = tmp_path / "windows.paf"
    raw.write_text("".join("\t".join(view) + "\n" for w in windows if (view := _window_view(whole, w))))
    out = tmp_path / "stitched.paf"
    stats = stitch(raw, windows, out)

    rows = [line.split("\t") for line in out.read_text().splitlines()]
    assert len(rows) == 1 and stats["joined"] == len(windows) - 1 and stats["trimmed"] == 0
    assert rows[0][:11] == whole[:11]
    assert rows[0][-1] == whole[-1]  # the CIGAR, base for base


def test_a_crossing_alignment_without_a_partner_is_trimmed_at_the_middle(tmp_path):
    rng = random.Random(3)
    ops = _cigar(rng, 600)
    windows = plan_windows({"q": 2000}, window=1200, overlap=300)
    first = windows[0]
    # only the first window reports it, reaching past the middle (1050)
    row = _row(first.name, 1200, 500, "+", 0, ops)
    raw = tmp_path / "windows.paf"
    raw.write_text("\t".join(row) + "\n")
    out = tmp_path / "stitched.paf"
    stats = stitch(raw, windows, out)
    (stitched,) = [line.split("\t") for line in out.read_text().splitlines()]
    assert stats["trimmed"] == 1
    assert stitched[0] == "q" and stitched[1] == "2000"
    assert int(stitched[2]) == 500 and int(stitched[3]) <= first.keep_end


def test_single_window_rows_pass_through_unchanged_but_for_the_name(tmp_path):
    windows = plan_windows({"contig_7": 800}, window=1000, overlap=100)
    row = [windows[0].name, "800", "10", "790", "-", "chr1", "5000", "100", "880", "770", "780", "60",
           "tp:A:P", "NM:i:10", "s1:i:700", "cg:Z:780="]
    raw = tmp_path / "windows.paf"
    raw.write_text("\t".join(row) + "\n")
    out = tmp_path / "stitched.paf"
    stitch(raw, windows, out)
    assert out.read_text() == "\t".join(["contig_7", *row[1:]]) + "\n"


def test_a_cut_drops_indels_left_at_the_new_ends():
    w = Window("w0", "q", 100, 0, 100, 0, 100, 0, 1)
    h = _hit(["w0", "100", "0", "60", "+", "chr1", "1000", "0", "57", "55", "62", "60", "cg:Z:30=2D5I25="], w)
    low, high = _split(h, 32, None)
    assert [op for _, op in low.ops] == ["="] and (low.qs, low.qe, low.ts, low.te) == (0, 30, 0, 30)
    assert high.ops == [(25, "=")] and (high.qs, high.qe, high.ts, high.te) == (35, 60, 32, 57)
    assert _strip(_hit(["w0", "100", "0", "5", "+", "chr1", "1000", "0", "0", "0", "5", "0", "cg:Z:5I"], w)) is None


# --- writing the windows ---------------------------------------------------

import gzip  # noqa: E402

from tools import minimap2_windows as mw  # noqa: E402

# The line-by-line text reading every upload went through before; the bulk
# reading must cut the same windows.
_TEXT = mw._write_windows_text


def _records_of(path):
    """(name, sequence) per record of a windows FASTA, however its lines are wrapped."""
    records, name, chunks = [], None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks)))
            name, chunks = line[1:], []
        else:
            chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records


def _fasta(seed, *, width, line_end="\n", blank_lines=False, final_newline=True, descriptions=False):
    rng = random.Random(seed)
    lengths, text = {}, []
    if blank_lines:
        text.append(line_end)
    for i in range(rng.randint(1, 5)):
        sequence = "".join(rng.choice("ACGTNacgtn-*RY") for _ in range(rng.choice([0, 1, 7, 95, 250, 1300])))
        name = f"chr{i}"
        lengths[name] = len(sequence)
        text.append(f">{name}{' description of ' + name if descriptions else ''}{line_end}")
        lines = [sequence[j:j + width] for j in range(0, len(sequence), width)] if width else [sequence]
        for line in lines:
            text.append(line + line_end)
            if blank_lines and rng.random() < 0.1:
                text.append(line_end)
    body = "".join(text)
    if not final_newline:
        body = body.rstrip("\r\n")
    return body, lengths


@pytest.mark.parametrize("chunk", [1, 3, 7, 64, 1 << 20])
def test_windows_are_cut_as_the_text_reading_cuts_them(tmp_path, monkeypatch, chunk):
    monkeypatch.setattr(mw, "_CHUNK_BYTES", chunk)
    monkeypatch.setattr(mw, "_write_windows_text", lambda *a: pytest.fail("an ordinary upload is read in bulk"))
    for seed in range(40):
        rng = random.Random(seed)
        body, lengths = _fasta(seed, width=rng.choice([0, 1, 60, 80]), line_end=rng.choice(["\n", "\r\n"]),
                               blank_lines=rng.random() < 0.5, final_newline=rng.random() < 0.5,
                               descriptions=rng.random() < 0.5)
        upload = tmp_path / f"u{seed}.fa"
        if rng.random() < 0.3:
            upload.write_bytes(gzip.compress(body.encode()))
        else:
            upload.write_bytes(body.encode())
        windows = plan_windows(lengths, window=100, overlap=10)
        by_source = {}
        for w in windows:
            by_source.setdefault(w.source, []).append(w)
        mw.write_windows(upload, windows, tmp_path / "fast.fa")
        expected = tmp_path / "text.fa"
        _TEXT(upload, by_source, expected)
        assert _records_of(tmp_path / "fast.fa") == _records_of(expected), seed


@pytest.mark.parametrize("body", [
    ">chr1\nACGT\rACGT\n",          # a CR that is not part of CRLF ends a line in text mode
    ">chr1\nACGT \nACGT\n",          # whitespace text mode strips
    ">chr1\nAC\tGT\n",
    ">chr1 \xe9t\xe9\nACGT\n",       # a non-ASCII header
    "﻿>chr1\nACGT\n",           # a byte-order mark
    "\r>chr1\nACGT\n",
])
def test_an_unusual_upload_is_read_in_text_mode_as_the_scan_read_it(tmp_path, body):
    upload = tmp_path / "u.fa"
    upload.write_bytes(body.encode())
    windows = plan_windows({"chr1": 8}, window=100, overlap=10)
    try:
        _TEXT(upload, {"chr1": windows}, tmp_path / "text.fa")
    except ValueError as error:
        with pytest.raises(ValueError, match=str(error)):
            mw.write_windows(upload, windows, tmp_path / "fast.fa")
        return
    mw.write_windows(upload, windows, tmp_path / "fast.fa")
    assert (tmp_path / "fast.fa").read_bytes() == (tmp_path / "text.fa").read_bytes()


def test_a_sequence_that_changed_since_the_scan_is_refused(tmp_path):
    upload = tmp_path / "u.fa"
    upload.write_text(">chr1\nACGTACGT\n")
    with pytest.raises(ValueError, match="chr1 changed length"):
        mw.write_windows(upload, plan_windows({"chr1": 9}, window=100, overlap=10), tmp_path / "w.fa")


def test_each_window_is_one_line(tmp_path):
    upload = tmp_path / "u.fa"
    upload.write_text(">chr1 assembled\n" + "\n".join(["ACGTACGTAC"] * 25) + "\n>chr2\nAC\nGT\n")
    windows = plan_windows({"chr1": 250, "chr2": 4}, window=100, overlap=10)
    mw.write_windows(upload, windows, tmp_path / "w.fa")
    lines = (tmp_path / "w.fa").read_text().splitlines()
    assert lines[0::2] == [f">{w.name}" for w in windows]
    sequence = "ACGTACGTAC" * 25
    assert lines[1::2] == [sequence[w.start:w.end] for w in windows[:-1]] + ["ACGT"]
