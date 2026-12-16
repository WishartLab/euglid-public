"""One validated streaming scan; checksum is independent of FASTA line wrapping."""
import gzip
import hashlib
import json
import logging
import os
import queue
import re
import threading
import uuid
from pathlib import Path

import numpy as np

from tools.fasta import compression_type, open_fasta_text
from services.upload_integrity import TRUNCATION_ERRORS, UploadIncomplete, incomplete_message

logger = logging.getLogger(__name__)

SCAN_FORMAT = "assembly-scan-v1"
INVALID = re.compile(r"[^ACGTRYSWKMBDHVN]")


def fingerprint(path):
    p = Path(path)
    s = p.stat()
    return {"path": str(p.resolve()), "size": s.st_size, "mtime_ns": s.st_mtime_ns,
            "ctime_ns": s.st_ctime_ns, "inode": s.st_ino}


def length_statistics(lengths):
    values = sorted(lengths, reverse=True)
    total, cumulative = sum(values), 0
    n50 = l50 = 0
    for i, length in enumerate(values):
        cumulative += length
        if cumulative * 2 >= total:
            n50, l50 = length, i + 1
            break
    return {"sequence_length": total, "contig_count": len(values), "n50": n50, "l50": l50}


class _Scan:
    """The scan's running state. ``line`` takes one decoded line, exactly as the
    scan has always read a FASTA in text mode. ``chunk`` takes many lines as
    bytes and gives the same result in bulk: header lines one at a time, runs of
    sequence lines at once while they hold only letters, and anything else
    (CR line ends, non-ASCII, spaces or other bytes in sequence) line by line.
    A ``sketch`` (tools.sourmash.SequenceSketch) is handed every record's
    sequence as it is read."""

    def __init__(self, sketch=None):
        self.sketch = sketch
        self.digest = hashlib.sha256()
        self.contigs = {}
        self.counts = [0] * 6  # length, A, C, T, G, contigs
        self.current = None
        self.gap_tail = 0
        self.gap_count = self.gap_bases = self.longest_gap = 0

    def line(self, line):
        if line.startswith(">"):
            self.header(line)
            return
        seq = line.strip().upper()
        if not seq:
            return
        if self.current is None or INVALID.search(seq):
            raise ValueError("FASTA contains invalid nucleotide sequence or data before its header")
        self._sequence(seq.encode("ascii"))

    def header(self, line):
        names = line[1:].split()
        if not names or names[0] in self.contigs:
            raise ValueError("FASTA has an empty or duplicate sequence identifier")
        if self.current is not None and not self.contigs[self.current]:
            raise ValueError("FASTA contains an empty contig")
        self.current = names[0]
        self.contigs[self.current] = 0
        self.counts[5] += 1
        self.digest.update(b"\x00>" + self.current.encode() + b"\x00")
        self.gap_tail = 0
        if self.sketch is not None:
            self.sketch.start_record()

    def chunk(self, data, starts_line=True):
        """Whole lines, or, when ``starts_line`` is False, the rest of a line
        whose start (all letters) came in the previous chunk, then whole lines."""
        if not starts_line:
            first = data.find(b"\n")
            end = len(data) if first < 0 else first + 1
            self._rest_of_line(data[:end])
            data = data[end:]
        if not data.isascii() or b"\r" in data:
            # Text mode's universal newlines, then each line decoded as UTF-8 in
            # turn, so the first problem in the file is the one reported.
            for line in data.replace(b"\r\n", b"\n").replace(b"\r", b"\n").split(b"\n"):
                self.line(line.decode("utf-8"))
            return
        pos, size = 0, len(data)
        while pos < size:
            if data.startswith(b">", pos):
                end = data.find(b"\n", pos)
                end = size if end < 0 else end + 1
                self.header(data[pos:end].decode("ascii"))
            else:
                end = data.find(b"\n>", pos)
                end = size if end < 0 else end + 1
                self.block(data[pos:end])
            pos = end

    def _rest_of_line(self, data):
        """The end of a sequence line whose letters so far are scanned: only
        trailing whitespace is stripped from it, as from the whole line. A lone
        CR still ends the line, as in text mode."""
        if not data.translate(None, _LETTERS_AND_NEWLINES):
            self.block(data)
            return
        rest, *lines = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n").split(b"\n")
        seq = rest.decode("utf-8").rstrip().upper()
        if INVALID.search(seq):
            raise ValueError("FASTA contains invalid nucleotide sequence or data before its header")
        if seq:
            self._sequence(seq.encode("ascii"))
        for line in lines:
            self.line(line.decode("utf-8"))

    def block(self, data):
        """Sequence lines, without headers."""
        other = data.translate(None, _IUPAC_LINES)
        if other.translate(None, _LETTERS):
            # Whitespace or other bytes, which the line-by-line reading strips
            # from the ends of a line and rejects elsewhere.
            for line in data.decode("ascii").split("\n"):
                self.line(line)
            return
        seq = data.replace(b"\n", b"").translate(_UPPERCASE)
        if not seq:
            return
        if self.current is None or other:
            raise ValueError("FASTA contains invalid nucleotide sequence or data before its header")
        self._sequence(seq)

    def _sequence(self, seq):
        """Uppercase IUPAC bases of the current contig, without line breaks.
        Gap runs continue across calls, as they do across lines. Bases are
        counted in one pass and gap runs found at once with numpy: counting
        each base with bytes.count, and visiting each run in Python, ran at
        about 40 MB/s on a gappy plant assembly."""
        self.digest.update(seq)
        if self.sketch is not None:
            self.sketch.add(seq)
        size = len(seq)
        self.contigs[self.current] += size
        self.counts[0] += size
        bases = np.frombuffer(seq, dtype=np.uint8)
        tally = np.bincount(bases, minlength=256)
        for i, base in enumerate(b"ACTG", 1):
            self.counts[i] += int(tally[base])
        n_bases = int(tally[ord("N")])
        if not n_bases:
            self.gap_tail = 0
            return
        edges = np.diff((bases == ord("N")).view(np.int8), prepend=np.int8(0), append=np.int8(0))
        starts, ends = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
        lengths = ends - starts
        continuation = bool(starts[0] == 0 and self.gap_tail > 0)
        self.gap_count += len(lengths) - continuation
        self.gap_bases += n_bases
        longest = int(lengths.max())
        if continuation:
            longest = max(longest, int(lengths[0]) + self.gap_tail)
        self.longest_gap = max(self.longest_gap, longest)
        tail = int(lengths[-1]) if ends[-1] == size else 0
        self.gap_tail = self.gap_tail + size if tail == size else tail


CHUNK_BYTES = 16 * 1024 * 1024
# An image or another binary file under a FASTA name; the decoding error alone
# would tell the person nothing.
NOT_TEXT = ("The file is not FASTA text: it holds bytes that are not text, as an image or another "
            "binary file does. A FASTA file is text whose first line starts with \">\".")
_LETTERS_AND_NEWLINES = bytes(range(65, 91)) + bytes(range(97, 123)) + b"\n"
_LETTERS = bytes(range(65, 91)) + bytes(range(97, 123))
_UPPERCASE = bytes.maketrans(bytes(range(97, 123)), bytes(range(65, 91)))
_IUPAC = b"ACGTRYSWKMBDHVN"
_IUPAC_LINES = _IUPAC + _IUPAC.lower() + b"\n"


def _read_ahead(path, kind, chunk_bytes, depth=2):
    """``(data, raw_position)`` for each read of ``chunk_bytes`` from the file,
    decompressed when ``kind`` is gzip, through the final empty read. A background
    thread reads ahead so decompression (zlib releases the GIL) overlaps the
    caller's work; it took about 10 s of a primate's 44 s scan on the same
    thread. An error reading is raised here, where the read that hit it would
    have been, and stopping early stops the reader. A gzip stream that stops
    early (a cut-short upload) is raised as UploadIncomplete, in words for the
    submitter rather than zlib's."""
    chunks = queue.Queue(maxsize=depth)
    stop = threading.Event()

    def put(item):
        while not stop.is_set():
            try:
                chunks.put(item, timeout=0.1)
                return True
            except queue.Full:
                continue
        return False

    def read():
        try:
            with Path(path).open("rb") as raw:
                stream = gzip.GzipFile(fileobj=raw) if kind == "gzip" else raw
                while True:
                    data = stream.read(chunk_bytes)
                    if not put((data, raw.tell(), None)) or not data:
                        return
        except TRUNCATION_ERRORS:
            put((b"", None, UploadIncomplete(incomplete_message("The genome file"))))
        except BaseException as exc:  # handed to the caller, raised there
            put((b"", None, exc))

    reader = threading.Thread(target=read, name="fasta-read-ahead", daemon=True)
    reader.start()
    try:
        while True:
            data, position, error = chunks.get()
            if error is not None:
                raise error
            yield data, position
            if not data:
                return
    finally:
        stop.set()
        reader.join()


def _chunks(path, chunk_bytes=CHUNK_BYTES):
    """The file's lines, decompressed, in pieces of about ``chunk_bytes``:
    ``(data, starts_line, raw_bytes_read)``. Pieces end at a line break, except
    that a line longer than a piece (an unwrapped chromosome) is passed on in
    pieces while they hold only letters."""
    kind = compression_type(path)
    if kind == "zip":
        raise ValueError(f"ZIP archive reached the FASTA pipeline without extraction: {path}")
    rest, starts_line = b"", True
    for data, position in _read_ahead(path, kind, chunk_bytes):
        if not data:
            break
        data = rest + data if rest else data
        cut = data.rfind(b"\n") + 1
        if cut:
            yield data[:cut], starts_line, position
            rest, starts_line = data[cut:], True
        elif not data.translate(None, _LETTERS):
            yield data, starts_line, position
            rest, starts_line = b"", False
        else:
            rest = data
    if rest:
        yield rest, starts_line, position


def iter_records(path, keep=lambda name: True, *, check_deadline=lambda: None, chunk_bytes=CHUNK_BYTES):
    """``(name, sequence)`` for each FASTA record whose name ``keep`` accepts.

    ``name`` is the header's first word (None for a header with none) and
    ``sequence`` the record's lines, each stripped of surrounding whitespace,
    joined: exactly what reading the file line by line in text mode and joining
    ``line.strip()`` gives, as ``assess_cds`` did. Lines before the first header
    belong to no record. Runs of plain sequence lines (letters and line breaks)
    are joined in bulk; anything else (carriage returns, other whitespace,
    non-ASCII) is read a line at a time, as before. ``_lines_records`` is that
    reading, kept to check this one.
    """
    name, parts, open_record = None, None, False
    for data, starts_line, _raw in _chunks(path, chunk_bytes):
        check_deadline()
        if not data.isascii() or b"\r" in data:
            # _chunks cuts after a line break, so CR LF pairs never straddle a
            # cut; a lone CR at a cut ends the line it closes either way.
            text = data.decode("utf-8").replace("\r\n", "\n").replace("\r", "\n")
            lines = text.split("\n")
            if text.endswith("\n"):
                lines.pop()
            if not starts_line and lines:
                if parts is not None:
                    parts.append(lines[0].rstrip())
                lines = lines[1:]
            for line in lines:
                if line.startswith(">"):
                    if open_record and parts is not None:
                        yield name, "".join(parts)
                    words = line[1:].split()
                    name, open_record = (words[0] if words else None), True
                    parts = [] if keep(name) else None
                elif parts is not None:
                    parts.append(line.strip())
            continue
        pos, size = 0, len(data)
        if not starts_line:
            # The rest of a line whose start, all letters, came before.
            end = data.find(b"\n")
            end = size if end < 0 else end + 1
            if parts is not None:
                parts.append(_plain(data[:end]) if not data[:end].translate(None, _LETTERS_AND_NEWLINES)
                             else data[:end].decode("ascii").rstrip())
            pos = end
        while pos < size:
            if data.startswith(b">", pos):
                end = data.find(b"\n", pos)
                end = size if end < 0 else end + 1
                if open_record and parts is not None:
                    yield name, "".join(parts)
                words = data[pos + 1:end].decode("ascii").split()
                name, open_record = (words[0] if words else None), True
                parts = [] if keep(name) else None
            else:
                end = data.find(b"\n>", pos)
                end = size if end < 0 else end + 1
                if parts is not None:
                    block = data[pos:end]
                    if not block.translate(None, _LETTERS_AND_NEWLINES):
                        parts.append(_plain(block))
                    else:
                        parts.extend(line.strip() for line in block.decode("ascii").split("\n"))
            pos = end
    if open_record and parts is not None:
        yield name, "".join(parts)


def _plain(block):
    """Letters and line breaks only: the letters, as text."""
    return block.replace(b"\n", b"").decode("ascii")


def _lines_records(path, keep=lambda name: True):
    """``iter_records`` reading line by line in text mode, as assess_cds did."""
    name, chunks, open_record = None, [], False
    with open_fasta_text(path) as file:
        for line in file:
            if line.startswith(">"):
                if open_record and keep(name):
                    yield name, "".join(chunks)
                words = line[1:].split()
                name, chunks, open_record = (words[0] if words else None), [], True
            elif open_record and keep(name):
                chunks.append(line.strip())
    if open_record and keep(name):
        yield name, "".join(chunks)


def scan_assembly(path, *, on_counts=None, check_deadline=lambda: None, chunk_bytes=CHUNK_BYTES, sketch=None):
    """Validate a FASTA and measure it in one streaming pass, handing its
    sequence to ``sketch`` when given. Reading in chunks scanned the 3.7 Gbp pea
    assembly in 50 s where reading line by line in text mode took 183 s;
    ``_scan_lines`` is that reading, kept to check this one."""
    before = fingerprint(path)
    scan = _Scan(sketch)
    try:
        for data, starts_line, raw_read in _chunks(path, chunk_bytes):
            check_deadline()
            scan.chunk(data, starts_line)
            if on_counts:
                on_counts(tuple(scan.counts), raw_read)
    except UnicodeDecodeError as exc:
        raise ValueError(NOT_TEXT) from exc
    return _manifest(path, before, scan)


def _scan_lines(path):
    """The scan reading the FASTA line by line in text mode, as it did before."""
    before = fingerprint(path)
    scan = _Scan()
    try:
        with open_fasta_text(path) as stream:
            for line in stream:
                scan.line(line)
    except UnicodeDecodeError as exc:
        raise ValueError(NOT_TEXT) from exc
    return _manifest(path, before, scan)


def _manifest(path, before, scan):
    contigs, counts = scan.contigs, scan.counts
    if not contigs or any(n == 0 for n in contigs.values()):
        raise ValueError("FASTA contains no sequences or an empty contig")
    if before != fingerprint(path):
        raise ValueError("FASTA changed during validation")
    canonical = sum(counts[1:5])
    return {"format": SCAN_FORMAT, "fingerprint": before, "counts": counts,
            "contigs": contigs, "checksum": {"algorithm": "sha256",
                "normalization": "ordered contigs: NUL > identifier NUL uppercase unwrapped sequence; v1",
                "value": scan.digest.hexdigest()},
            "statistics": {**length_statistics(contigs.values()),
                "gc_fraction_acgt": (counts[2] + counts[4]) / canonical if canonical else None,
                "ambiguous_bases": counts[0] - canonical,
                "n_bases": scan.gap_bases, "gap_runs": scan.gap_count, "longest_gap": scan.longest_gap,
                "gap_definition": "one or more consecutive N bases, across sequence lines"}}


def _unchanged(saved, current):
    # Size and modification/change times agree on every host that shares the
    # file over NFS; inode numbers and resolved paths need not.
    return all(saved.get(key) == current[key] for key in ("size", "mtime_ns", "ctime_ns"))


def cached_reference_scan(path, *, check_deadline=lambda: None):
    """Return ``(scan, reused)`` for a reference FASTA, scanning it at most once.

    A reference is never rewritten in place (a rebuild replaces the file), so its
    scan is kept beside it as ``<fasta>.scan.json`` and reused while the file's
    size, mtime and ctime are unchanged. Writing the cache is best effort and
    uses a unique temporary name, so concurrent comparisons against the same
    reference cannot collide: a failed write only costs a later run a rescan.
    """
    path = Path(path)
    cache = path.with_name(path.name + ".scan.json")
    try:
        saved = json.loads(cache.read_text())
    except (OSError, ValueError):
        saved = None
    if (isinstance(saved, dict) and saved.get("format") == SCAN_FORMAT
            and all(key in saved for key in ("contigs", "statistics", "checksum"))
            and _unchanged(saved.get("fingerprint") or {}, fingerprint(path))):
        return saved, True
    scan = scan_assembly(path, check_deadline=check_deadline)
    keep_reference_scan(path, scan)
    return scan, False


def keep_reference_scan(path, scan):
    """Keep ``scan`` of the reference FASTA ``path`` for ``cached_reference_scan``."""
    path = Path(path)
    cache = path.with_name(path.name + ".scan.json")
    tmp = cache.with_name(f".{cache.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")
    try:
        tmp.write_text(json.dumps(scan))
        tmp.replace(cache)
    except OSError as exc:
        logger.warning("Could not keep the scan of %s for reuse: %s", path, exc)
        tmp.unlink(missing_ok=True)
