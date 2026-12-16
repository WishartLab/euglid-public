"""minimap2 over chromosome-scale queries, in overlapping windows stitched back.

minimap2 maps each query sequence on one thread, holding every seed hit of the
whole sequence while it chains them. A chromosome-scale upload therefore keeps
only as many threads busy as there are sequences in a batch, and needs about
0.2 GiB per Mb of sequence in flight (pea, measured 14 October 2026: seven
chromosomes of 372-579 Mb, killed out of memory at 104 GiB).

Sequences longer than ``window`` are cut into windows that overlap by
``overlap``, so every thread has work and memory is bounded by threads x window.
Each window answers for the query span up to the middle of its overlaps. An
alignment that crosses that middle in both neighbouring windows is cut where the
two agree on an aligned base (the same query base matched to the same target
base) and joined, so it comes back as one PAF record. A crossing alignment
without such a partner is trimmed at the middle instead.

Uploads with no sequence longer than ``window`` are mapped exactly as before.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy

from tools.fasta import open_fasta_binary, open_fasta_text
from tools.minimap2 import run_minimap2

WINDOW_BP = 10_000_000
OVERLAP_BP = 200_000
_CIGAR = re.compile(r"(\d+)([=XIDM])")


@dataclass
class Window:
    name: str          # what minimap2 sees
    source: str        # the uploaded sequence
    length: int        # its full length
    start: int         # 0-based, half-open span of the window in the source
    end: int
    keep_start: int    # the part of the source this window answers for
    keep_end: int
    index: int
    count: int


def plan_windows(lengths: dict[str, int], window: int = WINDOW_BP, overlap: int = OVERLAP_BP) -> list[Window]:
    """Windows in upload order; a sequence no longer than ``window`` is one."""
    if not 0 < overlap < window:
        raise ValueError("overlap must be positive and shorter than the window")
    planned, step = [], window - overlap
    for source, length in lengths.items():
        starts = [0]
        while starts[-1] + window < length:
            starts.append(starts[-1] + step)
        spans = [(start, min(start + window, length)) for start in starts]
        middles = [(spans[i + 1][0] + spans[i][1]) // 2 for i in range(len(spans) - 1)]
        for i, (start, end) in enumerate(spans):
            planned.append(Window(
                name=f"w{len(planned)}", source=source, length=length, start=start, end=end,
                keep_start=middles[i - 1] if i else 0, keep_end=middles[i] if i < len(middles) else length,
                index=i, count=len(spans)))
    return planned


# The fast reading takes sequence lines of printable ASCII without spaces,
# ending in LF or CRLF, and headers of printable ASCII and tabs. Anything else
# (a CR that is not part of CRLF, other whitespace or control bytes,
# non-ASCII) is read line by line in text mode instead, exactly as the scan
# read it. 256 KB pieces stay in a core's cache while they are checked and
# their line ends removed.
_HEADER_BYTES = bytes(range(0x20, 0x7F)) + b"\t"
_CHUNK_BYTES = 256 << 10


class _Unusual(Exception):
    """The upload holds bytes only text-mode reading takes as the scan did."""


def write_windows(query_fasta: Path, windows: list[Window], out_fasta: Path) -> None:
    """Write every window as its own record, on one line.

    The upload is read in pieces whose line ends are removed in bulk, and each
    window is written as soon as its bases have arrived, so no more than about
    a window is held in memory. Measured with 1 GB on production (23 October
    2026): 2.4 s, against 9.1 s line by line in text mode (8.3 against 17.3 s
    gzipped), and minimap2 waits for it. An unusual upload is still read line
    by line (_write_windows_text)."""
    by_source: dict[str, list[Window]] = {}
    for w in windows:
        by_source.setdefault(w.source, []).append(w)
    try:
        with open_fasta_binary(query_fasta) as fasta, out_fasta.open("wb") as out:
            _write_bulk(fasta, by_source, out)
    except _Unusual:
        _write_windows_text(query_fasta, by_source, out_fasta)


def _write_bulk(fasta, by_source: dict[str, list[Window]], out) -> None:
    record, header = _Record(None, None, out), bytearray()
    in_header, at_line_start = False, True
    while chunk := fasta.read(_CHUNK_BYTES):
        pos, size = 0, len(chunk)
        while pos < size:
            if in_header:
                end = chunk.find(b"\n", pos)
                if end == -1:
                    header += chunk[pos:]
                    break
                header += chunk[pos:end]
                record.finish()
                name = _name(header)
                record, header = _Record(name, by_source[name], out), bytearray()
                in_header, at_line_start, pos = False, True, end + 1
            elif at_line_start and chunk[pos] == 0x3E:  # ">"
                in_header, pos = True, pos + 1
            else:
                end = chunk.find(b"\n>", pos)
                stop = size if end == -1 else end + 1
                record.add(chunk[pos:stop])
                at_line_start, pos = chunk[stop - 1] == 0x0A, stop
    record.finish()
    if in_header:
        name = _name(header)
        _Record(name, by_source[name], out).finish()


class _Record:
    """One upload sequence, its windows written as their bases arrive. Before
    the first header there is no sequence, and nothing is written."""

    def __init__(self, name: str | None, windows: list[Window] | None, out):
        self.name, self.windows, self.out = name, windows, out
        self.length = windows[0].length if windows else 0
        self.bases = bytearray()   # the sequence from offset self.start on
        self.start = self.size = self.written = 0
        self.after_cr = False

    def add(self, raw: bytes) -> None:
        if self.after_cr and not raw.startswith(b"\n"):
            raise _Unusual
        self.after_cr = False
        if b"\r" in raw:  # CRLF line ends, the last perhaps split from its LF
            self.after_cr = raw.endswith(b"\r")
            if raw.count(b"\r") - self.after_cr != raw.count(b"\r\n"):
                raise _Unusual
            raw = raw[:-1] if self.after_cr else raw
            raw = raw.replace(b"\r\n", b"\n")
        bases = raw.replace(b"\n", b"")
        if bases:
            codes = numpy.frombuffer(bases, numpy.uint8)
            if codes.min() < 0x21 or codes.max() > 0x7E:
                raise _Unusual
        if self.windows is None:
            return
        self.bases += bases
        self.size += len(bases)
        if self.size > self.length:
            raise ValueError(f"Upload sequence {self.name} changed length since it was scanned")
        self._write_complete()

    def _write_complete(self) -> None:
        while self.written < len(self.windows) and self.windows[self.written].end <= self.size:
            w = self.windows[self.written]
            with memoryview(self.bases) as view:
                self.out.write(b">%s\n" % w.name.encode())
                self.out.write(view[w.start - self.start:w.end - self.start])
                self.out.write(b"\n")
            self.written += 1
            keep = self.windows[self.written].start if self.written < len(self.windows) else self.size
            del self.bases[:keep - self.start]
            self.start = keep

    def finish(self) -> None:
        if self.after_cr:
            raise _Unusual
        if self.windows is None:
            return
        self._write_complete()
        if self.size != self.length or self.written != len(self.windows):
            raise ValueError(f"Upload sequence {self.name} changed length since it was scanned")


def _name(header: bytearray) -> str:
    header = bytes(header).removesuffix(b"\r")
    if header.translate(None, _HEADER_BYTES):
        raise _Unusual
    words = header.split(None, 1)
    return words[0].decode("ascii") if words else ""


def _write_windows_text(query_fasta: Path, by_source: dict[str, list[Window]], out_fasta: Path) -> None:
    """write_windows for an unusual upload: line by line, in text mode."""
    def flush(name, chunks, out):
        if name is None:
            return
        sequence = "".join(chunks)
        for w in by_source[name]:
            if len(sequence) != w.length:
                raise ValueError(f"Upload sequence {name} changed length since it was scanned")
            out.write(f">{w.name}\n")
            piece = sequence[w.start:w.end]
            for i in range(0, len(piece), 80):
                out.write(piece[i:i + 80])
                out.write("\n")

    name, chunks = None, []
    with open_fasta_text(query_fasta) as fasta, out_fasta.open("w") as out:
        for line in fasta:
            if line.startswith(">"):
                flush(name, chunks, out)
                words = line[1:].split(None, 1)
                name, chunks = (words[0] if words else ""), []
            else:
                chunks.append(line.strip())
        flush(name, chunks, out)


@dataclass
class Hit:
    """One PAF row in source coordinates, CIGAR in target order."""
    window: Window
    columns: list[str]
    qs: int
    qe: int
    strand: str
    target: str
    ts: int
    te: int
    mapq: int
    ops: list[tuple[int, str]]
    tags: list[str] = field(default_factory=list)


def _hit(columns: list[str], window: Window) -> Hit:
    tags = columns[12:]
    cigar = next((t[5:] for t in tags if t.startswith("cg:Z:")), None)
    if cigar is None:
        raise ValueError("Windowed minimap2 rows need a CIGAR (-c)")
    return Hit(window=window, columns=columns, qs=int(columns[2]) + window.start, qe=int(columns[3]) + window.start,
               strand=columns[4], target=columns[5], ts=int(columns[7]), te=int(columns[8]), mapq=int(columns[11]),
               ops=[(int(n), op) for n, op in _CIGAR.findall(cigar)], tags=tags)


def _match_runs(hit: Hit, lo: int, hi: int):
    """``(q_start, q_end, diagonal)`` of the '=' runs with query bases in [lo, hi).
    The diagonal is t - q on '+' and t + q on '-' (q the matched query base)."""
    t = hit.ts
    q = hit.qs if hit.strand == "+" else hit.qe
    for n, op in hit.ops:
        if op in "=M":
            if hit.strand == "+":
                a, b = max(q, lo), min(q + n, hi)
                if a < b:
                    yield a, b, t - q
                q += n
            else:
                # bases q-1 .. q-n meet t .. t+n-1: t + q_base is constant (t + q - 1)
                a, b = max(q - n, lo), min(q, hi)
                if a < b:
                    yield a, b, t + q - 1
                q -= n
            t += n
        elif op == "X":
            q = q + n if hit.strand == "+" else q - n
            t += n
        elif op == "I":
            q = q + n if hit.strand == "+" else q - n
        elif op == "D":
            t += n


def _shared(left: Hit, right: Hit, lo: int, hi: int, middle: int):
    """``(q*, t*)``: the query base nearest ``middle`` both hits match to the same target base."""
    runs: dict[int, list[tuple[int, int]]] = {}
    for a, b, d in _match_runs(right, lo, hi):
        runs.setdefault(d, []).append((a, b))
    best = None
    for a, b, d in _match_runs(left, lo, hi):
        for c, e in runs.get(d, ()):
            x, y = max(a, c), min(b, e)
            if x < y:
                q = min(max(middle, x), y - 1)
                if best is None or abs(q - middle) < abs(best[0] - middle):
                    best = (q, q + d if left.strand == "+" else d - q)
    return best


def _split(hit: Hit, q_star: int, exact_t: int | None):
    """``(low, high)`` parts of ``hit``: query below ``q_star`` and from it on.

    With ``exact_t`` the cut is at the match of base ``q_star`` to ``exact_t``:
    it opens the high part on '+' and closes it on '-', so two hits sharing
    that match concatenate exactly. Otherwise the cut is at ``q_star`` and
    indels at the new ends are dropped."""
    low_ops, high_ops = [], []
    t, q = hit.ts, (hit.qs if hit.strand == "+" else hit.qe)
    forward = hit.strand == "+"
    cut_t = None
    # On '+' the low part comes first in target order; on '-' the high part.
    first, second = (low_ops, high_ops) if forward else (high_ops, low_ops)
    current = first
    for n, op in hit.ops:
        if current is second:
            second.append((n, op))
            continue
        consumes_q = op in "=MXI"
        if forward:
            # bases q .. q+n-1; the low part holds bases below q_star
            # a deletion right before base q_star stays low, so the high part
            # opens on the base itself
            if consumes_q and q + n > q_star:
                k = q_star - q  # bases still in the low part
                if k:
                    first.append((k, op))
                second.append((n - k, op))
                cut_t = t + (k if op != "I" else 0)
                current = second
            else:
                first.append((n, op))
        else:
            # bases q-1 .. q-n; the high part holds bases at or above q_star
            if consumes_q and q - n < q_star:
                k = q - q_star  # bases still in the high part
                if k:
                    first.append((k, op))
                second.append((n - k, op))
                cut_t = t + (k if op != "I" else 0)
                current = second
            elif not consumes_q and q <= q_star:
                second.append((n, op))
                cut_t = t
                current = second
            else:
                first.append((n, op))
        if current is first:
            if op in "=MXI":
                q = q + n if forward else q - n
            if op in "=MXD":
                t += n
    if cut_t is None:
        cut_t = hit.te
    low = Hit(hit.window, hit.columns, hit.qs, q_star, hit.strand, hit.target,
              hit.ts if forward else cut_t, cut_t if forward else hit.te, hit.mapq, low_ops, hit.tags)
    high = Hit(hit.window, hit.columns, q_star, hit.qe, hit.strand, hit.target,
               cut_t if forward else hit.ts, hit.te if forward else cut_t, hit.mapq, high_ops, hit.tags)
    if exact_t is not None:
        at_match = (high.ops and high.ops[0][1] in "=M" and high.ts == exact_t) if forward else \
                   (high.ops and high.ops[-1][1] in "=M" and high.te == exact_t + 1)
        if not at_match:
            raise ValueError("Window cut is not at the shared match")
    else:
        low, high = _strip(low), _strip(high)
    return low, high


def _strip(hit: Hit):
    """Drop indels from both ends, moving the coordinates with them."""
    ops = list(hit.ops)
    qs, qe, ts, te = hit.qs, hit.qe, hit.ts, hit.te
    forward = hit.strand == "+"
    while ops and ops[0][1] in "ID":
        n, op = ops.pop(0)
        if op == "D":
            ts += n
        elif forward:
            qs += n
        else:
            qe -= n
    while ops and ops[-1][1] in "ID":
        n, op = ops.pop()
        if op == "D":
            te -= n
        elif forward:
            qe -= n
        else:
            qs += n
    if not any(op in "=MX" for _, op in ops):
        return None
    return Hit(hit.window, hit.columns, qs, qe, hit.strand, hit.target, ts, te, hit.mapq, ops, hit.tags)


def _row(source: str, length: int, pieces: list[Hit]) -> str:
    """One PAF row from query-ordered pieces of one alignment."""
    forward = pieces[0].strand == "+"
    ordered = pieces if forward else pieces[::-1]
    ops: list[tuple[int, str]] = []
    for piece in ordered:
        for n, op in piece.ops:
            if ops and ops[-1][1] == op:
                ops[-1] = (ops[-1][0] + n, op)
            else:
                ops.append((n, op))
    matches = sum(n for n, op in ops if op in "=M")
    block = sum(n for n, _ in ops)
    edits = sum(n for n, op in ops if op in "XID")
    first = pieces[0]
    tp = "P" if any(next((t[5:] for t in p.tags if t.startswith("tp:A:")), "P") == "P" for p in pieces) else "S"
    return "\t".join([source, str(length), str(pieces[0].qs), str(pieces[-1].qe), first.strand,
                      first.target, first.columns[6], str(ordered[0].ts), str(ordered[-1].te),
                      str(matches), str(block), str(max(p.mapq for p in pieces)),
                      f"tp:A:{tp}", f"NM:i:{edits}", "cg:Z:" + "".join(f"{n}{op}" for n, op in ops)])


def stitch(raw_paf: Path, windows: list[Window], out_paf: Path) -> dict:
    """Rewrite windowed rows in source coordinates; returns join statistics."""
    by_name = {w.name: w for w in windows}
    hits: dict[str, list[list[Hit]]] = {}
    passthrough: list[tuple[str, int, int, str]] = []
    order = {}
    for w in windows:
        order.setdefault(w.source, len(order))
        hits.setdefault(w.source, [[] for _ in range(w.count)])
    with raw_paf.open() as handle:
        for line in handle:
            columns = line.rstrip("\n").split("\t")
            w = by_name[columns[0]]
            if w.count == 1:
                columns[0] = w.source
                passthrough.append((w.source, int(columns[2]), int(columns[7]), "\t".join(columns)))
            else:
                hits[w.source][w.index].append(_hit(columns, w))

    stats = {"joined": 0, "trimmed": 0, "dropped_outside": 0}
    rows = list(passthrough)
    for source, per_window in hits.items():
        if not per_window or len(per_window) == 1:
            continue
        ws = [w for w in windows if w.source == source]
        # the hits each window answers for; a crossing pair is linked at its shared match
        kept = [[h for h in per_window[k] if h.qe > ws[k].keep_start and h.qs < ws[k].keep_end]
                for k in range(len(ws))]
        stats["dropped_outside"] += sum(len(per_window[k]) - len(kept[k]) for k in range(len(ws)))
        incoming: dict[tuple[int, int], tuple[int, int]] = {}
        outgoing: dict[tuple[int, int], tuple[int, int, int, int]] = {}
        for k in range(len(ws) - 1):
            middle = ws[k].keep_end
            lo, hi = ws[k + 1].start, ws[k].end
            lefts = [(i, h) for i, h in enumerate(kept[k]) if h.qs < middle < h.qe]
            rights = [(j, h) for j, h in enumerate(kept[k + 1]) if h.qs < middle < h.qe]
            used = set()
            for i, left in sorted(lefts, key=lambda item: item[1].qs - item[1].qe):
                best = None
                for j, right in rights:
                    if j in used or right.target != left.target or right.strand != left.strand:
                        continue
                    point = _shared(left, right, lo, hi, middle)
                    if point and (best is None or abs(point[0] - middle) < abs(best[1][0] - middle)):
                        best = (j, point)
                if best:
                    j, (q_star, t_star) = best
                    used.add(j)
                    outgoing[(k, i)] = (k + 1, j, q_star, t_star)
                    incoming[(k + 1, j)] = (q_star, t_star)

        def piece(k, i):
            h = kept[k][i]
            w = ws[k]
            if (k, i) in incoming:
                _, h = _split(h, *incoming[(k, i)])
            elif h.qs < w.keep_start:
                _, h = _split(h, w.keep_start, None)
                stats["trimmed"] += 1
            if h is None:
                return None
            if (k, i) in outgoing:
                h, _ = _split(h, outgoing[(k, i)][2], outgoing[(k, i)][3])
            elif h.qe > w.keep_end:
                h, _ = _split(h, w.keep_end, None)
                stats["trimmed"] += 1
            return h

        for k in range(len(ws)):
            for i, h in enumerate(kept[k]):
                if (k, i) in incoming:
                    continue  # emitted from the start of its chain
                chain, key = [], (k, i)
                while key is not None:
                    p = piece(*key)
                    if p is not None:
                        chain.append(p)
                    link = outgoing.get(key)
                    key = (link[0], link[1]) if link else None
                chain = [p for p in chain if p is not None and p.ops]
                if not chain:
                    continue
                stats["joined"] += len(chain) - 1
                untouched = len(chain) == 1 and chain[0].qs == h.qs and chain[0].qe == h.qe
                if untouched:
                    columns = list(h.columns)
                    columns[0], columns[1] = source, str(ws[k].length)
                    columns[2], columns[3] = str(h.qs), str(h.qe)
                    rows.append((source, h.qs, h.ts, "\t".join(columns)))
                else:
                    rows.append((source, chain[0].qs, chain[0].ts, _row(source, ws[k].length, chain)))
    rows.sort(key=lambda row: (order[row[0]], row[1], row[2]))
    with out_paf.open("w") as out:
        for row in rows:
            out.write(row[3] + "\n")
    return stats


def run_minimap2_windowed(*, target_fasta: Path, query_fasta: Path, output_paf: Path, lengths: dict[str, int],
                          work_dir: Path, window: int = WINDOW_BP, overlap: int = OVERLAP_BP,
                          runner=run_minimap2, **minimap2) -> dict:
    """Map ``query_fasta`` with ``runner`` (run_minimap2) and its options; long
    sequences in windows. Returns what was windowed and joined, for the receipt."""
    windows = plan_windows(lengths, window, overlap)
    if all(w.count == 1 for w in windows):
        runner(target_fasta=target_fasta, query_fasta=query_fasta, output_paf=output_paf, **minimap2)
        return {"windowed_sequences": 0}
    work_dir.mkdir(parents=True, exist_ok=True)
    windows_fasta, raw_paf = work_dir / "windows.fa", work_dir / "windows.paf"
    write_windows(query_fasta, windows, windows_fasta)
    try:
        runner(target_fasta=target_fasta, query_fasta=windows_fasta, output_paf=raw_paf, **minimap2)
        stats = stitch(raw_paf, windows, output_paf)
    finally:
        windows_fasta.unlink(missing_ok=True)
    stats.update(windowed_sequences=len({w.source for w in windows if w.count > 1}),
                 windows=sum(1 for w in windows if w.count > 1), window=window, overlap=overlap)
    return stats
