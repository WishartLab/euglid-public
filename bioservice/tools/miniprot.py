"""Thin wrapper around the `miniprot` spliced protein-to-genome aligner.

miniprot aligns the reference's protein sequences to the uploaded genome, so it
still places conserved genes when the nucleotide alignment has given up on the
introns and intergenic sequence around them. It is the second, farther-reaching
evidence track for submission annotation; `services/submission_proteins.py`
turns its hits into candidate placements.

Output is miniprot's GFF3 (`--gff`), where each alignment is a `##PAF` line
(query length, frameshift and in-frame-stop counts) followed by an `mRNA` row
(coordinates, rank, identity) and its `CDS` rows. `parse_miniprot_gff()` pairs
those up and converts to 1-based inclusive coordinates.
"""
from __future__ import annotations

import logging
import shutil
import subprocess
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator

logger = logging.getLogger(__name__)


@dataclass
class MiniprotHit:
    """One protein-to-genome alignment, 1-based inclusive coordinates."""
    protein: str            # query name: the reference gene row id
    protein_length: int
    protein_start: int      # aligned protein interval, 1-based inclusive
    protein_end: int
    contig: str
    start: int
    stop: int
    strand: str             # "+" or "-"
    rank: int               # 1 = primary alignment for this protein
    score: int
    identity: float
    positive: float
    frameshifts: int
    stop_codons: int
    cds: list[list[int]] = field(default_factory=list)

    @property
    def coverage(self) -> float:
        if self.protein_length <= 0:
            return 0.0
        return (self.protein_end - self.protein_start + 1) / self.protein_length


def have_miniprot() -> bool:
    return shutil.which("miniprot") is not None


def miniprot_version() -> str | None:
    if not have_miniprot():
        return None
    try:
        result = subprocess.run(
            ["miniprot", "--version"], capture_output=True, text=True, timeout=10,
        )
        if result.returncode == 0:
            return (result.stdout or "").strip() or None
    except (subprocess.SubprocessError, OSError) as exc:
        logger.debug("miniprot --version failed: %s", exc)
    return None


class MiniprotRun:
    """miniprot running in the background, writing GFF3 to ``output_gff`` and
    its messages to ``log``: one run per genetic code, one after another (see
    ``start_miniprot``). ``process`` is the run in progress. ``wait`` returns
    the GFF3 or raises; ``stop`` ends the runs. ``wall_seconds`` is their own
    time, from the first start to the last exit, however late it is collected."""

    def __init__(self, runs: list[tuple[list[str], Path]], output_gff: Path, log: Path):
        self.output_gff, self.log = output_gff, log
        self.started, self.finished = time.monotonic(), None
        self._pending, self._lock, self._stopped, self._error = list(runs), threading.Lock(), False, None
        self.process, self._destination = self._next()
        self._reaper = threading.Thread(target=self._reap, name="miniprot-reaper", daemon=True)
        self._reaper.start()

    def _next(self) -> tuple[subprocess.Popen, Path]:
        cmd, destination = self._pending.pop(0)
        logger.info("Running miniprot: %s", " ".join(cmd))
        with destination.open("w", encoding="utf-8") as out, self.log.open("a", encoding="utf-8") as messages:
            messages.write(f"# {' '.join(cmd)}\n")
            messages.flush()
            return subprocess.Popen(cmd, stdout=out, stderr=messages), destination

    def _reap(self) -> None:
        try:
            while True:
                self.process.wait()
                if self.process.returncode == 0 and self._destination != self.output_gff:
                    _append_gff(self._destination, self.output_gff)
                with self._lock:
                    if self.process.returncode != 0 or self._stopped or not self._pending:
                        return
                    self.process, self._destination = self._next()
        except Exception as exc:  # reported by wait()
            self._error = exc
        finally:
            self.finished = time.monotonic()

    @property
    def wall_seconds(self) -> float | None:
        return None if self.finished is None else self.finished - self.started

    def wait(self, timeout: float | None = None) -> Path:
        """The GFF3 once every run has exited; a failure raises, and so does
        overrunning ``timeout`` (subprocess.TimeoutExpired), after stopping it."""
        self._reaper.join(timeout)
        if self._reaper.is_alive():
            self.stop()
            raise subprocess.TimeoutExpired(self.process.args, timeout)
        if self._error is not None:
            raise RuntimeError(f"miniprot failed: {self._error}") from self._error
        if self.process.returncode != 0:
            raise RuntimeError(f"miniprot failed (rc={self.process.returncode}): {self._log_tail()}")
        return self.output_gff

    def stop(self) -> None:
        with self._lock:
            self._stopped = True
            if self.process.poll() is None:
                self.process.kill()
        self._reaper.join()

    def _log_tail(self, limit: int = 2000) -> str:
        try:
            text = self.log.read_text(errors="replace")
        except OSError:
            return ""
        return text[-limit:]


def start_miniprot(
    genome_fasta: Path,
    protein_fasta: Path | list[tuple[int, Path]],
    output_gff: Path,
    *,
    threads: int = 4,
) -> MiniprotRun:
    """Start aligning proteins to `genome_fasta`, writing GFF3 to
    `output_gff`; the run's `wait` collects it.

    `protein_fasta` is one FASTA, read with the standard genetic code, or
    ``[(translation_table, fasta), ...]``. miniprot indexes the genome's
    translation under one code (`-T`), so each set runs in turn, in the order
    given, and its alignments are appended to the GFF3 with IDs of their own.
    Running them in turn rather than together keeps one genome index in memory.

    The genome may be plain or gzip FASTA; miniprot sniffs the compression.
    """
    sets = [(1, protein_fasta)] if isinstance(protein_fasta, Path) else list(protein_fasta)
    if not sets:
        raise ValueError("no protein FASTA to align")
    if not genome_fasta.exists():
        raise FileNotFoundError(f"genome FASTA missing: {genome_fasta}")
    for _table, fasta in sets:
        if not fasta.exists():
            raise FileNotFoundError(f"protein FASTA missing: {fasta}")
    output_gff.parent.mkdir(parents=True, exist_ok=True)
    log = output_gff.with_name(f"{output_gff.name}.log")
    log.write_text("", encoding="utf-8")

    runs = []
    for index, (table, fasta) in enumerate(sets):
        # The first set writes the GFF3 itself, under miniprot's own ID prefix.
        prefix, destination = ("MP", output_gff) if index == 0 else \
            (f"MPT{table}_", output_gff.with_name(f"{output_gff.name}.T{table}.part"))
        runs.append((["miniprot", "-t", str(threads), "-T", str(table), "-P", prefix, "--gff",
                      str(genome_fasta), str(fasta)], destination))
    return MiniprotRun(runs, output_gff, log)


def _append_gff(part: Path, output_gff: Path) -> None:
    """Append a later set's GFF3 to the first's, without its version line."""
    with part.open("r", encoding="utf-8") as source, output_gff.open("a", encoding="utf-8") as out:
        for line in source:
            if not line.startswith("##gff-version"):
                out.write(line)
    part.unlink()


def _attributes(raw: str) -> dict[str, str]:
    attrs = {}
    for item in raw.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            attrs[key] = value
    return attrs


def _paf_tags(cols: list[str]) -> dict[str, str]:
    tags = {}
    for col in cols:
        parts = col.split(":", 2)
        if len(parts) == 3:
            tags[parts[0]] = parts[2]
    return tags


def parse_miniprot_gff_lines(lines: Iterable[str]) -> Iterator[MiniprotHit]:
    """Yield hits from miniprot GFF3 text. Raises ValueError on a layout the
    pipeline cannot attribute, since a misread hit would be a wrong gene."""
    pending: dict | None = None
    open_hits: dict[str, MiniprotHit] = {}
    for raw in lines:
        line = raw.rstrip("\n")
        if not line:
            continue
        if line.startswith("##PAF\t"):
            cols = line.split("\t")
            if len(cols) < 13 or cols[5] == "*":
                pending = None  # unmapped query (only printed with -u)
                continue
            tags = _paf_tags(cols[13:])
            pending = {
                "protein": cols[1], "protein_length": int(cols[2]),
                "frameshifts": int(tags.get("fs", 0)), "stop_codons": int(tags.get("st", 0)),
            }
            continue
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) < 9:
            continue
        contig, _source, feature, start, stop, score, strand, _phase, raw_attrs = cols[:9]
        attrs = _attributes(raw_attrs)
        if feature == "mRNA":
            target = attrs.get("Target", "").split()
            if pending is None or len(target) != 3 or target[0] != pending["protein"]:
                raise ValueError("miniprot GFF mRNA row without its matching ##PAF line")
            hit = MiniprotHit(
                protein=pending["protein"], protein_length=pending["protein_length"],
                protein_start=int(target[1]), protein_end=int(target[2]),
                contig=contig, start=int(start), stop=int(stop), strand=strand,
                rank=int(attrs.get("Rank", 1)),
                score=int(float(score)) if score not in ("", ".") else 0,
                identity=float(attrs.get("Identity", 0)), positive=float(attrs.get("Positive", 0)),
                frameshifts=pending["frameshifts"], stop_codons=pending["stop_codons"],
            )
            open_hits[attrs["ID"]] = hit
            pending = None
            yield hit
        elif feature == "CDS":
            parent = open_hits.get(attrs.get("Parent", ""))
            if parent is not None:
                parent.cds.append([int(start), int(stop)])


def parse_miniprot_gff(path: Path) -> dict[str, list[MiniprotHit]]:
    """Read a miniprot GFF3 into ``{protein: [hits sorted by rank]}``."""
    by_protein: dict[str, list[MiniprotHit]] = {}
    if not path.exists():
        return by_protein
    with path.open("r", encoding="utf-8") as fh:
        for hit in parse_miniprot_gff_lines(fh):
            by_protein.setdefault(hit.protein, []).append(hit)
    for hits in by_protein.values():
        hits.sort(key=lambda h: (h.rank, -h.score))
    return by_protein
