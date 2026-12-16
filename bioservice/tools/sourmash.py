import collections
import csv
import math
import multiprocessing
import os
import json
import subprocess
import tempfile
import threading
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from tools import branchwater

SEARCH_BATCH_SIZE = 100
# Sketch parameters a reference must share with the query to be scored.
_PARAMETERS = ("ksize", "moltype", "seed", "num", "scaled")
BRANCHWATER_ENGINE = "branchwater manysearch"
SOURMASH_ENGINE = "sourmash search"


@dataclass(frozen=True)
class SourmashMatch:
    """One reference's score against the query signature.

    ``similarity`` is the *max containment* of the two sketches (the larger of
    "query k-mers found in the reference" and the reverse). Unlike Jaccard it
    does not penalise a partial or fragmented upload for being smaller than the
    reference. ``ani`` is sourmash's average-nucleotide-identity estimate derived
    from that containment; it is None when sourmash reports none, and callers
    must treat it as meaningless when the containment is tiny, since a handful
    of shared hashes still produces a number. The search leaves the ANI
    confidence interval empty: ``ani_confidences`` computes it for the
    candidates a user is offered.
    """
    similarity: float
    ani: float | None
    query_containment: float | None = None
    reference_containment: float | None = None
    shared_hashes: int | None = None
    query_hashes: int | None = None
    reference_hashes: int | None = None
    ani_ci_low: float | None = None
    ani_ci_high: float | None = None


class SketchRun:
    """``sourmash sketch dna`` running in the background, so a caller can read
    the same FASTA for something else meanwhile. ``wait`` returns the signature
    path or raises; ``stop`` abandons the sketch. ``seconds`` is the sketch's
    own wall time once it has finished."""

    def __init__(self, genome_fasta, ksize=31, scaled=1000):
        genome_fasta = Path(genome_fasta).resolve()
        self.signature_path = genome_fasta.parent / f"{genome_fasta.name}.sig"
        self.seconds = None
        self._stderr = tempfile.TemporaryFile()
        self._started = time.monotonic()
        try:
            self._process = subprocess.Popen(
                ["sourmash", "sketch", "dna", "-p", f"k={ksize},scaled={scaled}",
                 str(genome_fasta), "-o", str(self.signature_path)],
                stdout=subprocess.DEVNULL, stderr=self._stderr)
        except BaseException:
            self._stderr.close()
            raise
        self._waiter = threading.Thread(target=self._reap, daemon=True)
        self._waiter.start()

    def _reap(self):
        self._process.wait()
        self.seconds = time.monotonic() - self._started

    def wait(self):
        self._waiter.join()
        try:
            if self._process.returncode != 0:
                self._stderr.seek(0)
                raise RuntimeError(self._stderr.read().decode(errors="replace"))
            return str(self.signature_path)
        finally:
            self._stderr.close()

    def stop(self):
        """End the sketch if it is still running, and drop what it wrote."""
        if self._process.poll() is None:
            self._process.kill()
        self._waiter.join()
        self._stderr.close()
        if self._process.returncode != 0:
            self.signature_path.unlink(missing_ok=True)


class SequenceSketch:
    """A FracMinHash sketch of sequence handed over record by record, as a
    FASTA scan reads it, so the upload is sketched without reading it again.

    Given each record's sequence with line breaks removed and whitespace
    stripped from every line, it holds the hashes ``sourmash sketch dna``
    gives: the k-mers within each record, skipping any with a base other than
    A, C, G or T. Pieces of a record overlap by k-1 bases, so k-mers across
    them are kept. sourmash releases the GIL while hashing, so pieces are hashed
    on ``threads`` threads (24 MB/s on one, about 100 MB/s on eight), keeping
    up with the scan; a sketch alone, in one process, read the file at 25 MB/s.

    With ``moltype`` "protein" or "dayhoff" it holds the amino-acid k-mers of
    all six frames instead (``ksize`` counted in residues), as ``sourmash
    sketch translate`` does; pieces then overlap by 3k-1 bases. Translating is
    about ten times the work of hashing DNA: 2.6 Mbp/s on one thread.
    """

    def __init__(self, ksize=31, scaled=1000, threads=8, moltype="DNA"):
        from sourmash import MinHash

        self._empty = lambda: MinHash(n=0, ksize=ksize, scaled=scaled, is_protein=moltype == "protein",
                                      dayhoff=moltype == "dayhoff")
        self.minhash = self._empty()
        self._ksize = ksize if moltype == "DNA" else 3 * ksize
        self._carry = b""
        self._pool = ThreadPoolExecutor(threads)
        self._pending = collections.deque()
        self._limit = 2 * threads

    def start_record(self):
        self._carry = b""

    def add(self, sequence):
        """More of the current record's sequence, as uppercase ASCII bytes."""
        data = self._carry + sequence if self._carry else sequence
        if len(data) >= self._ksize:
            self._pending.append(self._pool.submit(self._hash, data))
            while len(self._pending) > self._limit:
                self.minhash.merge(self._pending.popleft().result())
        self._carry = data[-(self._ksize - 1):]

    def _hash(self, data):
        minhash = self._empty()
        minhash.add_sequence(data, force=True)
        return minhash

    def save(self, path, filename, name=None):
        """Wait for the hashing and write the signature, as ``sourmash sketch``
        names it, to ``path``; returns the path."""
        from sourmash import SourmashSignature
        from sourmash.save_load import SaveSignaturesToLocation

        while self._pending:
            self.minhash.merge(self._pending.popleft().result())
        self.close()
        Path(path).unlink(missing_ok=True)
        with SaveSignaturesToLocation(str(path)) as save:
            save.add(SourmashSignature(self.minhash, filename=str(filename), name=name))
        return str(path)

    def close(self):
        """Stop hashing; safe to call more than once."""
        for future in self._pending:
            future.cancel()
        self._pending.clear()
        self._pool.shutdown(wait=True, cancel_futures=True)


def start_sourmash_sketch(genome_fasta, ksize=31, scaled=1000):
    """Start sketching ``genome_fasta``; see ``SketchRun``."""
    return SketchRun(genome_fasta, ksize=ksize, scaled=scaled)


def run_sourmash_sketch(genome_fasta, ksize=31, scaled=1000):
    """
    Run sourmash sketch on the given genome FASTA file and returns the path to the signature file generated.

    ``ksize`` and ``scaled`` must match the parameters the reference signatures
    were built with, otherwise ``sourmash compare`` shares no hashes with the
    stored signature and reports zero similarity.
    """
    return start_sourmash_sketch(genome_fasta, ksize=ksize, scaled=scaled).wait()


def search_engine():
    """What ``run_sourmash_search_many`` scores with on this host: branchwater's
    multithreaded manysearch where the plugin is installed (the pipeline host),
    otherwise ``sourmash search`` in batches. Both give the same scores."""
    return BRANCHWATER_ENGINE if branchwater.sourmash_binary() else SOURMASH_ENGINE


def run_sourmash_search_many(query_sig, reference_sigs, *, threads=16, details=None, described=None):
    """Score every reference, retaining all scores.

    Returns ``SourmashMatch`` objects positionally aligned with
    ``reference_sigs``; ``None`` for a reference sharing no hashes with the
    query. Every reference must be readable and sketched with the query's
    parameters: a reference that cannot be scored raises, so callers cannot
    return results from a subset. ``details``, when given, receives the engine
    and, for branchwater, its versions. ``described``, when given, maps
    resolved reference paths to their known ``_describe_reference`` values;
    branchwater's search reads only the others for them, and adds those.
    """
    binary = branchwater.sourmash_binary()
    if details is not None:
        details["engine"] = BRANCHWATER_ENGINE if binary else SOURMASH_ENGINE
    if binary:
        return _search_with_branchwater(query_sig, reference_sigs, binary=binary, threads=threads, details=details,
                                        described=described)
    # Batching bounds CLI arguments and the signatures loaded into each search
    # process. It never limits which references compete.
    matches = []
    for start in range(0, len(reference_sigs), SEARCH_BATCH_SIZE):
        matches.extend(_search_batch(query_sig, reference_sigs[start:start + SEARCH_BATCH_SIZE]))
    return matches


def _search_with_branchwater(query_sig, reference_sigs, *, binary, threads, details, described=None):
    """Score with branchwater's manysearch: every reference in one run, on
    ``threads`` threads.

    manysearch reports each match by its sketch's MD5, not its path, and exits
    0 after leaving out references it cannot read or whose sketches do not
    match. So, while it runs, every reference is also read here, in parallel:
    its MD5 attributes rows to paths, and its parameters are checked against the
    query's, as the batched search checks them.
    """
    if not reference_sigs:
        return []
    resolved = [Path(s).resolve() for s in reference_sigs]
    unique = list(dict.fromkeys(resolved))
    query_sig = str(Path(query_sig).resolve())

    from sourmash import load_file_as_signatures

    query_signature, = load_file_as_signatures(query_sig)
    query = query_signature.minhash
    expected = tuple(getattr(query, key) for key in _PARAMETERS)
    with tempfile.TemporaryDirectory(prefix="manysearch-") as work:
        work = Path(work)
        pathlist = work / "references.txt"
        pathlist.write_text("".join(f"{path}\n" for path in unique))
        out_csv, log = work / "manysearch.csv", work / "manysearch.log"
        process = branchwater.manysearch(query_sig, pathlist, out_csv, log=log, threads=threads,
                                         ksize=query.ksize, scaled=query.scaled, binary=binary,
                                         moltype=query.moltype)
        try:
            known = described if described is not None else {}
            unknown = [path for path in unique if str(path) not in known]
            fresh = dict(zip(unknown, _describe_references(unknown, workers=threads)))
            if described is not None:
                described.update({str(path): value for path, value in fresh.items()})
            described = {path: fresh[path] if path in fresh else known[str(path)] for path in unique}
            for path, (parameters, _md5, _size) in described.items():
                if parameters != expected:
                    raise ValueError(f"Reference sketch parameters do not match the query: {path}")
        except BaseException:
            branchwater.stop(process)
            raise
        rows = branchwater.collect_manysearch(process, out_csv, log, expected=len(unique))
        if details is not None:
            details.update(_branchwater_versions(log))

    query_md5 = query_signature.md5sum()
    size_by_md5 = {md5: size for _parameters, md5, size in described.values()}
    by_md5 = {}
    for row in rows:
        md5 = row.get("match_md5")
        if row.get("query_md5") != query_md5 or md5 not in size_by_md5:
            raise ValueError("manysearch returned an unexpected query or reference")
        score = _unit_interval(row.get("max_containment"))
        by_md5[md5] = SourmashMatch(
            similarity=score, ani=_optional_float(row.get("max_containment_ani")),
            query_containment=_unit_interval(row.get("containment")),
            reference_containment=_unit_interval(row.get("containment_target_in_query")),
            shared_hashes=int(row["intersect_hashes"]), query_hashes=len(query),
            reference_hashes=size_by_md5[md5])
    return [by_md5.get(described[path][1]) for path in resolved]


def _describe_reference(path):
    """A reference signature's sketch parameters, MD5 and hash count."""
    from sourmash import load_file_as_signatures

    signature, = load_file_as_signatures(str(path))
    minhash = signature.minhash
    return tuple(getattr(minhash, key) for key in _PARAMETERS), signature.md5sum(), len(minhash)


def _describe_references(paths, workers):
    """``_describe_reference`` for each path, in order. Loading is CPU-bound and
    holds the GIL, so a large catalogue is read by a pool of processes (10 s
    for the 1,347 references on 16, against 29 s on 16 threads). Spawned, not
    forked: the bioservice's request threads may hold locks. Spawned workers
    import the caller's main module, so a script calling this needs an
    ``if __name__ == "__main__"`` guard (uvicorn and pytest have one)."""
    if workers <= 1 or len(paths) < 2 * workers:
        return [_describe_reference(path) for path in paths]
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as pool:
        return list(pool.map(_describe_reference, paths, chunksize=4))


def _branchwater_versions(log):
    text = Path(log).read_text(errors="replace") if Path(log).is_file() else ""
    plugin = branchwater.run_details(log)["version"]
    core = next((line.split("version", 1)[1].strip(" .=") for line in text.splitlines()
                 if "This is sourmash version" in line), None)
    return {"sourmash_plugin_branchwater": plugin, "branchwater_sourmash": core}


def _unit_interval(value):
    number = float(value)
    if not math.isfinite(number) or not 0 <= number <= 1:
        raise ValueError(f"Invalid sourmash containment: {value!r}")
    return number


def _optional_float(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return number if math.isfinite(number) else None


def containments_in(target_sigs, reference_sigs, *, threads=16):
    """How much of each target sketch every reference holds: ``{target: {reference:
    |T ∩ R| / |T|}}`` by path, for pairs sharing a hash, a target never against
    itself. One branchwater manysearch (references as queries, targets as the
    database) where the plugin is installed, else in this process."""
    from sourmash import load_file_as_signatures

    targets = [str(Path(t).resolve()) for t in target_sigs]
    references = list(dict.fromkeys(str(Path(r).resolve()) for r in reference_sigs))
    loaded = {path: next(iter(load_file_as_signatures(path))) for path in targets}
    found = {target: {} for target in targets}
    binary = branchwater.sourmash_binary()
    if binary is None:
        for reference_path in references:
            reference, = load_file_as_signatures(reference_path)
            for target_path, target in loaded.items():
                if target_path == reference_path or not len(target.minhash):
                    continue
                shared = target.minhash.count_common(reference.minhash, downsample=True)
                if shared:
                    found[target_path][reference_path] = shared / len(target.minhash)
        return found
    minhash = next(iter(loaded.values())).minhash
    md5s = {path: md5 for path, (_parameters, md5, _size) in zip(references, _describe_references(references, threads))}
    by_md5 = {}
    for path, md5 in md5s.items():
        by_md5.setdefault(md5, []).append(path)
    target_by_md5 = {signature.md5sum(): path for path, signature in loaded.items()}
    with tempfile.TemporaryDirectory(prefix="containments-") as work:
        work = Path(work)
        (work / "references.txt").write_text("".join(f"{path}\n" for path in references))
        (work / "targets.txt").write_text("".join(f"{path}\n" for path in targets))
        out_csv, log = work / "manysearch.csv", work / "manysearch.log"
        process = branchwater.manysearch(work / "references.txt", work / "targets.txt", out_csv, log=log,
                                         threads=threads, ksize=minhash.ksize, scaled=minhash.scaled,
                                         binary=binary, moltype=minhash.moltype)
        rows = branchwater.collect_manysearch(process, out_csv, log, expected=len(targets))
    for row in rows:
        target = target_by_md5.get(row.get("match_md5"))
        if target is None or row.get("query_md5") not in by_md5:
            raise ValueError("manysearch returned an unexpected sketch")
        for reference in by_md5[row["query_md5"]]:
            if reference != target:
                found[target][reference] = _unit_interval(row["containment_target_in_query"])
    return found


def ani_confidences(query_sig, reference_sigs, confidence=0.95):
    """The ``confidence`` interval of the max-containment ANI estimate between
    the query and each reference, as ``(low, high)``, positionally aligned with
    ``reference_sigs``. The query is read once."""
    from sourmash import load_file_as_signatures

    query, = load_file_as_signatures(str(Path(query_sig).resolve()))
    intervals = []
    for reference_sig in reference_sigs:
        reference, = load_file_as_signatures(str(Path(reference_sig).resolve()))
        estimate = query.minhash.max_containment_ani(reference.minhash, estimate_ci=True, confidence=confidence)
        intervals.append((estimate.ani_low, estimate.ani_high))
    return intervals


def _search_batch(query_sig, reference_sigs):
    """Score one query signature against a bounded group in a single call.

    Returns ``SourmashMatch`` objects positionally aligned with
    ``reference_sigs``. A reference sourmash reported nothing for comes back as
    ``None``: that means the two share no hashes at all, which is not the same
    as a low score.

    ``run_sourmash_compare`` spawns one subprocess per reference, each of which
    reloads and re-parses the query — fine as a batch cost, but the submission
    flow scores the entire registered reference catalogue while a user waits.

    Uses ``sourmash search`` rather than ``sourmash compare``. ``compare``
    returns a matrix whose header is the signatures' *internal* names (the FASTA
    they were built from, which is neither unique nor derivable from the path)
    and whose columns are reordered relative to the input, so there is no
    reliable way to attribute a score back to the reference it came from.
    ``search`` reports the signature path it matched, which there is.
    """
    if not reference_sigs:
        return []

    resolved = [Path(s).resolve() for s in reference_sigs]
    query_sig = str(Path(query_sig).resolve())

    # -o rather than --csv /dev/stdout: search also prints a human-readable
    # table to stdout, which would interleave with the CSV.
    fd, out_path = tempfile.mkstemp(suffix=".csv")
    os.close(fd)
    try:
        result = subprocess.run(
            [
                "sourmash", "search", query_sig,
                *[str(p) for p in resolved],
                # Max containment instead of the default Jaccard: a partial or
                # fragmented upload should still score highly against the right
                # reference, and containment is what sourmash derives its ANI
                # estimate from (the `ani` CSV column appears only in this mode).
                "--max-containment",
                "--fail-on-empty-database",
                "--threshold", "0",    # report even very weak matches
                "-n", "0",             # no cap on the number reported
                "--quiet",
                "-o", out_path,
            ],
            capture_output=True,
            text=True,
        )
        if result.returncode != 0:
            raise RuntimeError(result.stderr)

        with open(out_path, newline="") as fh:
            rows = list(csv.DictReader(fh))

        # The search CLI deduplicates by sketch MD5, even for different files
        # and accessions. Recover each file's sketch identity so equal references
        # receive equal scores regardless of which batch they fall in.
        from sourmash import load_file_as_signatures

        query_signature, = load_file_as_signatures(query_sig)
        query = query_signature.minhash
        md5_by_path = {}
        details_by_md5 = {}
        for path in dict.fromkeys(resolved):
            signature, = load_file_as_signatures(str(path))
            if any(getattr(signature.minhash, key) != getattr(query, key) for key in _PARAMETERS):
                raise ValueError(f"Reference sketch parameters do not match the query: {path}")
            md5 = signature.md5sum()
            md5_by_path[path] = md5
            if md5 not in details_by_md5:
                ref = signature.minhash
                shared = query.count_common(ref)
                details_by_md5[md5] = dict(query_containment=shared / len(query) if len(query) else None,
                    reference_containment=shared / len(ref) if len(ref) else None,
                    shared_hashes=shared, query_hashes=len(query), reference_hashes=len(ref))

        by_md5 = {}
        for row in rows:
            filename = row.get("filename")
            similarity = row.get("similarity")
            if not filename or similarity in (None, ""):
                raise ValueError("Incomplete sourmash search row")
            score = float(similarity)
            if not math.isfinite(score) or not 0 <= score <= 1:
                raise ValueError("Invalid sourmash similarity")
            ani_raw = row.get("ani")
            try:
                ani = float(ani_raw) if ani_raw not in (None, "") else None
            except ValueError:
                ani = None
            path = Path(filename).resolve()
            if path not in md5_by_path or row.get("md5") != md5_by_path[path]:
                raise ValueError("Sourmash returned an unexpected reference path")
            by_md5[md5_by_path[path]] = SourmashMatch(similarity=score, ani=ani, **details_by_md5[md5_by_path[path]])

        return [by_md5.get(md5_by_path[p]) for p in resolved]
    finally:
        os.unlink(out_path)


def run_sourmash_compare_many(query_sig, reference_sigs):
    """Batch scores only, positionally aligned with ``reference_sigs``.

    Thin wrapper over ``run_sourmash_search_many`` for callers that only need
    the containment score; the ranking pipeline uses the richer form.
    """
    return [
        match.similarity if match is not None else None
        for match in run_sourmash_search_many(query_sig, reference_sigs)
    ]


def run_sourmash_compare(genome_sig1, genome_sig2):
    """
    Run sourmash compare between two signatures and return similarity score.

    Single-pair comparison. For scoring a query against a set of references use
    ``run_sourmash_compare_many``, which scores bounded batches.
    """
    genome_sig1 = Path(genome_sig1).resolve()
    genome_sig2 = Path(genome_sig2).resolve()

    cmd = [
        "sourmash", "compare",
        str(genome_sig1),
        str(genome_sig2),
        "--force",
        "--quiet",
        "--csv", "/dev/stdout",
    ]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True
    )

    if result.returncode != 0:
        raise RuntimeError(result.stderr)

    # Parse CSV output to get similarity score
    lines = result.stdout.splitlines()
    if len(lines) < 2:
        raise RuntimeError("Unexpected output from sourmash compare")

    # The similarity score is in the second line, second column
    similarity_score = float(lines[1].split(",")[1])
    return similarity_score
