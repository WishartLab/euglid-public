"""File-based submission pipeline (FASTA upload).

Single-track flow. Every submission is matched to the best available reference
genome and compared against it:

  1. Scan the uploaded FASTA in one streaming pass, collecting sequence length,
     A/C/T/G and contig counts. For gated submissions these are streamed to
     Rails as they accumulate so the browser can show them live.
  2. Validate (minimum eukaryotic size).
  3. Read every complete reference with a registered signature via the Rails
     API, and score every reference against the upload's sourmash sketch (built
     from the sequence step 1 reads): with branchwater's manysearch where the
     plugin is installed, else sourmash search in batches.
  4. Either hand the ranked candidates back to Rails (``precheck``, browser
     uploads), which selects the top one and stores the ranking, or select the
     highest scorer here.

Rails then runs a minimap2 comparison of the upload against the selected
reference; that comparison is the product.

There is no de novo gene prediction. ``settings.actg_similarity_threshold``
therefore decides nothing: a weak match is still offered (flagged as weak), and
having *no* reference to offer is an error.
"""
from __future__ import annotations

import logging
import queue
import shutil
import threading
import time
from dataclasses import replace
from pathlib import Path
from typing import Callable, NamedTuple

from clients import rails_client
from config import settings
from schemas import FileAnnotationRequest, MatchCandidate, PipelineResult, ScanStats
from tools.sourmash import (
    SEARCH_BATCH_SIZE,
    SOURMASH_ENGINE,
    SequenceSketch,
    ani_confidences,
    containments_in,
    run_sourmash_compare,
    run_sourmash_search_many,
    run_sourmash_sketch,
    search_engine,
)
from tools.fasta import open_fasta_text
from contextlib import nullcontext
from services import signature_copies, upload_copies
from services.assembly_scan import scan_assembly
from services.protein_tier import PROTEIN_TIER_POLICY, rerank, with_ranks
from services.assembly_contamination import PROKARYOTE_POLICY, prokaryote_refusal, prokaryote_screen
from pipelines.refusals import UploadRefused
from pipelines.sourmash_signature import COARSE_SIGNATURE
from services.ComparativeJson import atomic_write_json
from services.run_receipt import RunReceipt, package_version, sha256_files
import hashlib
import json

logger = logging.getLogger(__name__)

# A product-level floor, not a FASTA validity rule. It was 10 Mbp until
# 23 October 2026; the collection now holds eukaryotes from 2.0 Mbp
# (microsporidia, Babesia, Theileria, Cryptosporidium, small yeasts). A
# bacterial genome passes it, matches no close reference and says so, and the
# contamination screen names it. One sequence is accepted, so a single
# chromosome can be compared with the reference sequence it aligns to (the
# report scopes its reference side).
MIN_EUKARYOTIC_BP = 1_000_000  # 1 Mbp


def _progress(job_id: str, progress: int, step: str) -> None:
    logger.info("[%s] %d%% %s", job_id, progress, step)
    rails_client.update_progress(job_id, progress, step)


def _resolve_data_path(raw_path: str) -> Path:
    """Resolve a path stored in the database to an absolute filesystem path.

    Artifact paths (sourmash signatures, CGView JSON, ...) are persisted either
    as absolute paths or as paths relative to the Rails application root
    (e.g. ``data/genomes/fungi/<acc>/genome.sig``). The bioservice must NOT
    resolve the relative form against its own current working directory: under
    Capistrano it runs from ``<release>/bioservice`` while the data directory
    lives one level up at ``<release>/data``. Anchoring relative paths to the
    Rails root (``settings.data_dir.parent``) makes resolution independent of
    the process cwd, so the signature lookup works whether uvicorn was launched
    from the app root (local dev) or the ``bioservice/`` subdir (production).
    """
    p = Path(raw_path)
    if p.is_absolute():
        return p
    return (settings.data_dir.parent / p).resolve()


def _estimate_actg(fasta_path: Path) -> tuple[int, int, int, int, int]:
    seq_len, a, c, t, g, _ = _scan_fasta(fasta_path)
    return seq_len, a, c, t, g


def _scan_stats(
    counts: tuple[int, int, int, int, int, int],
    bytes_read: int,
    bytes_total: int,
    complete: bool,
) -> ScanStats:
    seq_len, a, c, t, g, contigs = counts
    return ScanStats(
        sequence_length=seq_len,
        adenine_count=a,
        cytosine_count=c,
        thymine_count=t,
        guanine_count=g,
        contig_count=contigs,
        bytes_read=bytes_read,
        bytes_total=bytes_total,
        complete=complete,
    )


def _scan_fasta(
    fasta_path: Path,
    on_stats: Callable[[ScanStats], None] | None = None,
    emit_seconds: float | None = None,
    manifest_path: Path | None = None,
    sketch: SequenceSketch | None = None,
) -> tuple[int, int, int, int, int, int]:
    """Return (seq_len, A, C, T, G, contig_count) in a single pass.

    When ``on_stats`` is given, the running counts are also handed to it every
    ``emit_seconds`` of wall clock so a caller can stream them somewhere. A time
    budget rather than a byte budget keeps the emit rate independent of disk
    throughput.
    """
    last_emit = time.monotonic()
    interval = settings.precheck_scan_emit_seconds if emit_seconds is None else emit_seconds
    def emit(counts, bytes_read):
        nonlocal last_emit
        now = time.monotonic()
        if on_stats and now - last_emit >= interval:
            on_stats(_scan_stats(counts, bytes_read, fasta_path.stat().st_size, complete=False))
            last_emit = now
    manifest = scan_assembly(fasta_path, on_counts=emit, sketch=sketch)
    if manifest_path is not None:
        atomic_write_json(manifest_path, manifest)
    return tuple(manifest["counts"])


_EMITTER_STOP = object()


class _StatsEmitter:
    """Ships live scan stats to Rails from a background thread.

    The scan loop must never block on HTTP. ``rails_client`` calls are
    synchronous, so emitting inline would add the request latency (or the whole
    timeout, if Rails is wedged) to the scan on every update — minutes of added
    latency over a large assembly.

    Updates are coalesced through a size-1 queue: if the sender is still busy,
    a new value replaces the undelivered one instead of queueing behind it. For
    a progress display only the newest value has any worth.
    """

    def __init__(self, job_id: str, progress: int, step: str) -> None:
        self._job_id = job_id
        self._progress = progress
        self._step = step
        self._queue: queue.Queue = queue.Queue(maxsize=1)
        self._thread = threading.Thread(
            target=self._run, name=f"scan-stats-{job_id}", daemon=True
        )
        self._thread.start()

    def __call__(self, stats: ScanStats) -> None:
        if not self._replace(stats):
            logger.debug("[%s] dropped a scan stats update", self._job_id)

    def _replace(self, item) -> bool:
        try:
            self._queue.put_nowait(item)
            return True
        except queue.Full:
            pass
        try:
            self._queue.get_nowait()
        except queue.Empty:
            pass
        try:
            self._queue.put_nowait(item)
            return True
        except queue.Full:
            return False

    def _run(self) -> None:
        while True:
            item = self._queue.get()
            if item is _EMITTER_STOP:
                return
            try:
                rails_client.update_scan_progress(
                    self._job_id, self._progress, self._step, item
                )
            except Exception as exc:  # never let a sender fault kill the thread
                logger.warning("[%s] scan stats emit failed: %s", self._job_id, exc)

    def close(self, final: ScanStats | None = None) -> None:
        """Stop the sender, then deliver ``final`` synchronously.

        Final delivery happens after the thread has stopped so a stale
        intermediate value can't land after it and overwrite the real counts.
        """
        self._replace(_EMITTER_STOP)
        self._thread.join(timeout=10.0)
        if final is not None:
            rails_client.update_scan_progress(
                self._job_id, self._progress, self._step, final
            )


class _Candidate(NamedTuple):
    """A reference genome worth sourmash-comparing the upload against.

    The display fields ride along because the Rails lookups below already
    return them — carrying them costs nothing and saves the status and
    results pages from having to re-fetch every candidate by accession.
    """
    accession: str
    signature_path: str
    genome_name: str | None = None
    common_name: str | None = None
    sequence_length: int | None = None
    proteome_signature_path: str | None = None
    lineage: dict | None = None


def _candidate_signatures() -> list[_Candidate]:
    """Enumerate all registered reference signatures, independent of composition.

    Catalogue failures propagate to the ranking stage; a partial search must
    never look like a successful best-reference result.
    """
    refs = rails_client.list_reference_genomes()
    return [
        _Candidate(
            accession=r["accession_number"],
            signature_path=r["sourmash_signature_path"],
            genome_name=r.get("genome_name"),
            common_name=r.get("common_name"),
            sequence_length=_as_int(r.get("sequence_length")),
            proteome_signature_path=r.get("proteome_signature_path"),
            lineage=r.get("lineage"),
        )
        for r in refs
    ]


def _as_int(value) -> int | None:
    """Genomes store sequence_length as a varchar; coerce leniently."""
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


# Why _rank_references failed to produce candidates. The distinction matters:
# an upload with nothing to compare against is a dead end either way, but a
# broken server should say so rather than blaming the user's file.
SCAN_FAILED      = "scan_failed"
SOURMASH_MISSING = "sourmash_missing"
SKETCH_FAILED    = "sketch_failed"
NO_REFERENCES    = "no_references"
NO_SIMILARITY    = "no_similarity"
REFERENCE_SEARCH_FAILED = "reference_search_failed"

_INFRASTRUCTURE_FAILURES = {SOURMASH_MISSING, SKETCH_FAILED, SCAN_FAILED, REFERENCE_SEARCH_FAILED}


def match_failure_message(reason: str | None) -> str:
    if reason in _INFRASTRUCTURE_FAILURES:
        return (
            "Reference matching is temporarily unavailable on this server. "
            "Your file was read successfully — please try again later."
        )
    if reason == NO_SIMILARITY:
        # There were references; none of them shared any k-mers at all. Saying
        # "no references available" here would be actively misleading.
        return (
            "This submission shares no detectable sequence similarity with any "
            "reference genome in the database. Check that the file is a "
            "eukaryotic nucleotide assembly."
        )
    return (
        "No reference genomes are available to compare this submission against. "
        "At least one reference genome with a sourmash signature must be built first."
    )


def _rank_references(
    job_id: str,
    fasta_path: Path,
    counts: tuple[int, int, int, int, int, int] | None = None,
    progress: Callable[[int, str], None] | None = None,
    receipt: RunReceipt | None = None,
    sketch: SequenceSketch | None = None,
) -> tuple[list[MatchCandidate], str | None]:
    """Score every candidate reference and return them ranked best-first.

    Returns ``(candidates, failure_reason)``. ``failure_reason`` is None on
    success; on failure the list is empty. Unlike the old best-only search,
    every score is kept — the runners-up were already being computed and thrown
    away, and the job records the ranking its reference was selected from.

    ``counts`` lets the caller pass composition numbers it already has, so a
    multi-gigabyte upload isn't read a second time. ``sketch`` is the upload's
    sketch when the scan that gave them built it, for the same reason.
    """
    if counts is None:
        try:
            counts = _scan_fasta(fasta_path)
        except Exception as exc:
            logger.warning("[%s] ACTG estimation failed: %s", job_id, exc)
            return [], SCAN_FAILED

    seq_len, a, c, t, g, _contigs = counts
    if seq_len == 0:
        return [], SCAN_FAILED

    if shutil.which("sourmash") is None:
        # A misconfigured server — the bioservice not launched inside the conda
        # env — must not look like "your genome matched nothing".
        logger.error(
            "[%s] 'sourmash' is not on PATH for the bioservice process; "
            "reference matching cannot run. Ensure the service is launched "
            "inside the euglid conda environment.", job_id,
        )
        return [], SOURMASH_MISSING

    try:
        with receipt.stage("reference_catalogue_retrieval") if receipt else nullcontext():
            candidates = _candidate_signatures()
    except Exception as exc:
        logger.warning("[%s] reference catalogue failed: %s", job_id, exc)
        return [], REFERENCE_SEARCH_FAILED
    if not candidates:
        logger.info("[%s] no reference genomes available to compare against", job_id)
        return [], NO_REFERENCES

    if progress:
        progress(15, f"Found {len(candidates)} database references to evaluate")

    try:
        if progress:
            progress(20, "Sketching uploaded genome for database matching")
        with receipt.stage("sourmash_sketching", ksize=settings.sourmash_ksize,
                           scaled=settings.sourmash_scaled,
                           sketched_during_validation=sketch is not None) if receipt else nullcontext():
            if sketch is not None:
                # Hashed from the sequence the validation scan read: what is
                # left is the last pieces' hashing and writing it out.
                fasta = Path(fasta_path).resolve()
                query_sig = sketch.save(fasta.parent / f"{fasta.name}.sig", fasta)
            else:
                query_sig = run_sourmash_sketch(
                    str(fasta_path),
                    ksize=settings.sourmash_ksize,
                    scaled=settings.sourmash_scaled,
                )
    except Exception as exc:
        logger.warning("[%s] sourmash sketch failed: %s", job_id, exc)
        return [], SKETCH_FAILED

    # A missing registered signature makes the search incomplete. Fail instead
    # of silently ranking a subset; sourmash checks readability/compatibility.
    usable: list[tuple[_Candidate, str]] = []
    for cand in candidates:
        sig_path = _resolve_data_path(cand.signature_path)
        if sig_path.is_file():
            usable.append((cand, str(sig_path)))
        else:
            logger.warning(
                "[%s] signature missing for %s: %s (from DB value %r)",
                job_id, cand.accession, sig_path, cand.signature_path,
            )
            return [], REFERENCE_SEARCH_FAILED

    if progress:
        progress(30, f"Matching genome against {len(usable)} database references")

    engine = search_engine()
    scoring = {"exhaustive": True, "max_containment": True, "engine": engine, "threshold": 0, "result_limit": 0,
               "coarse_scaled": settings.sourmash_coarse_scaled, "finalists": settings.sourmash_fine_finalists}
    if engine == SOURMASH_ENGINE:
        scoring.update(batch_size=SEARCH_BATCH_SIZE, fail_on_empty_database=True)
    else:
        scoring.update(threads=settings.sourmash_search_threads)
    search_details: dict = {}
    try:
        with (receipt.stage("sourmash_scoring", **scoring) if receipt else nullcontext()) as stage:
            matches, searched, finalists, known, local = _score_references(query_sig, usable, search_details)
            if len(matches) != len(usable):
                raise ValueError("Incomplete reference scoring result")
            if stage is not None:
                stage["parameters"]["references_rescored"] = len(finalists)
                if any(search_details["signature_copies"].values()):
                    stage["parameters"]["signature_copies"] = search_details["signature_copies"]
            if receipt:
                missing = [path for path, digest in zip(searched, known) if digest is None]
                hashed = dict(zip(missing, sha256_files(missing)))
                digests = [digest if digest is not None else hashed[path] for path, digest in zip(searched, known)]
                entries = [{"accession": cand.accession, "sha256": digest}
                           for (cand, _path), digest in zip(usable, digests)]
                receipt.data["catalogue"] = {"scope": "all complete references with registered signatures",
                    "count": len(entries), "entries": entries,
                    "identity_sha256": hashlib.sha256(json.dumps(entries, sort_keys=True).encode()).hexdigest(),
                    "release": None}

    except Exception as exc:
        logger.warning("[%s] batch compare failed: %s", job_id, exc)
        return [], REFERENCE_SEARCH_FAILED

    threshold = settings.actg_similarity_threshold
    ani_floor = settings.sourmash_ani_min_containment
    scored = [
        (cand, path, match)
        for (cand, path), match in zip(usable, matches)
        if match is not None
    ]
    # Finalists, scored at full resolution, come first.
    scored.sort(key=lambda item: (item[0].accession not in finalists, -item[2].similarity, item[0].accession))
    # The 95% ANI interval is shown for the offered candidates only, so it is
    # computed for them alone, not for the whole catalogue. It is a display
    # figure: one that cannot be computed is left out, not a failed match.
    offered = [i for i, (_cand, _path, match) in enumerate(scored[: settings.precheck_candidate_count])
               if match.similarity >= ani_floor and getattr(match, "ani_ci_low", None) is None]
    if offered:
        try:
            intervals = ani_confidences(query_sig, [local.get(scored[i][1], scored[i][1]) for i in offered])
        except Exception as exc:
            logger.warning("[%s] ANI intervals failed: %s", job_id, exc)
            intervals = []
        for i, (low, high) in zip(offered, intervals):
            cand, path, match = scored[i]
            scored[i] = (cand, path, replace(match, ani_ci_low=low, ani_ci_high=high))

    ranked = [
        MatchCandidate(
            rank=i + 1,
            accession=cand.accession,
            score=match.similarity,
            above_threshold=match.similarity >= threshold,
            # A few shared hashes still yield an ANI number; only pass it on
            # when the containment is large enough for it to be an estimate.
            estimated_ani=(
                round(match.ani, 4)
                if match.ani is not None and match.similarity >= ani_floor
                else None
            ),
            query_containment=getattr(match, "query_containment", None),
            reference_containment=getattr(match, "reference_containment", None),
            shared_hashes=getattr(match, "shared_hashes", None),
            query_hashes=getattr(match, "query_hashes", None),
            reference_hashes=getattr(match, "reference_hashes", None),
            ani_ci_low=getattr(match, "ani_ci_low", None) if match.similarity >= ani_floor else None,
            ani_ci_high=getattr(match, "ani_ci_high", None) if match.similarity >= ani_floor else None,
            genome_name=cand.genome_name,
            common_name=cand.common_name,
            sequence_length=cand.sequence_length,
        )
        for i, (cand, _path, match) in enumerate(scored)
    ]

    score_counts = {}
    for candidate in ranked:
        score_counts[candidate.score] = score_counts.get(candidate.score, 0) + 1
    for i, candidate in enumerate(ranked):
        candidate.tied_candidates = score_counts[candidate.score]
        candidate.score_gap_to_next = candidate.score - ranked[i + 1].score if i + 1 < len(ranked) else None
    if not ranked or ranked[0].estimated_ani is None or ranked[0].estimated_ani < settings.protein_tier_below_ani:
        _refuse_prokaryote(job_id, fasta_path, query_sig, receipt, progress)
        ranked = _protein_tier(job_id, fasta_path, ranked, [cand for cand, _path in usable], receipt, progress)
    if receipt:
        receipt.data["candidates"] = [candidate.model_dump() for candidate in ranked]
        receipt.data["software_versions"] = {"sourmash": package_version("sourmash"),
            **{key: value for key, value in search_details.items() if key not in ("engine", "signature_copies")}}
        receipt.save()

    if not ranked:
        # We had signatures to compare against, but sourmash reported no shared
        # hashes with any of them.
        return [], NO_SIMILARITY

    if progress:
        progress(55, f"Ranked {len(ranked)} database reference matches")

    logger.info(
        "[%s] ranked %d references; best %s (max containment %.3f, ANI %s, threshold %.2f)",
        job_id, len(ranked), ranked[0].accession, ranked[0].score,
        f"{ranked[0].estimated_ani:.4f}" if ranked[0].estimated_ani is not None else "n/a",
        threshold,
    )
    return ranked, None


def _score_references(query_sig, usable, details):
    """Score the upload against every reference in two tiers: each reference's
    coarse sketch (``genome.coarse.sig``, ``settings.sourmash_coarse_scaled``),
    then the finalists' full sketches. Finalists are the top
    ``settings.sourmash_fine_finalists`` by coarse score among those sharing a
    coarse hash (ties broken by accession), and every reference without a
    coarse sketch.

    Returns the matches aligned with ``usable`` (full-resolution for
    finalists, coarse for the rest), the file each score came from, the
    finalists' accessions, each searched file's SHA-256 where already known
    (else None), and the copy read for each searched file. Reading every full
    sketch took 407 s on the pipeline host, which reads them over the network;
    the coarse ones are a tenth of the size. With the collection's references
    as uploads, the 50 finalists held every full-resolution top-five candidate
    at or above the ANI floor (FASTA_PIPELINE.md, "Reference ranking").
    Signatures on a network share are read from this host's copies
    (services/signature_copies.py): the same bytes, so the same scores.
    """
    from sourmash import load_file_as_signatures
    from sourmash.save_load import SaveSignaturesToLocation

    paths = [path for _cand, path in usable]
    coarse = [Path(path).with_name(COARSE_SIGNATURE) for path in paths]
    have = [i for i, path in enumerate(coarse) if path.is_file()]
    finalists = set(range(len(usable))) - set(have)
    matches, searched = [None] * len(usable), list(paths)
    known_sha256, local = {}, {}
    copies = {"reused": 0, "copied": 0}

    def search(query, originals):
        references = signature_copies.prepare(originals, workers=settings.sourmash_search_threads)
        described = {str(Path(ref.path).resolve()): ref.described for ref in references if ref.described}
        found = run_sourmash_search_many(query, [ref.path for ref in references],
                                         threads=settings.sourmash_search_threads, details=details,
                                         described=described)
        signature_copies.remember(references, described)
        for ref in references:
            if ref.local:
                copies["copied" if ref.copied else "reused"] += 1
                local[ref.original] = ref.path
                known_sha256[ref.original] = ref.sha256
        return found

    if have:
        query = next(iter(load_file_as_signatures(str(query_sig)))).to_mutable()
        query.minhash = query.minhash.downsample(scaled=settings.sourmash_coarse_scaled)
        query_coarse = Path(f"{query_sig}.coarse.sig")
        query_coarse.unlink(missing_ok=True)
        with SaveSignaturesToLocation(str(query_coarse)) as out:
            out.add(query)
        try:
            found = search(str(query_coarse), [str(coarse[i]) for i in have])
        finally:
            query_coarse.unlink(missing_ok=True)
        if len(found) != len(have):
            raise ValueError("Incomplete coarse scoring result")
        for i, match in zip(have, found):
            matches[i], searched[i] = match, str(coarse[i])
        leaders = sorted((i for i in have if matches[i] is not None and matches[i].similarity > 0),
                         key=lambda i: (-matches[i].similarity, usable[i][0].accession))
        finalists |= set(leaders[: settings.sourmash_fine_finalists])
    chosen = sorted(finalists)
    if chosen:
        fine = search(query_sig, [paths[i] for i in chosen])
        if len(fine) != len(chosen):
            raise ValueError("Incomplete reference scoring result")
        for i, match in zip(chosen, fine):
            matches[i], searched[i] = match, paths[i]
    details["signature_copies"] = copies
    return (matches, searched, {usable[i][0].accession for i in chosen},
            [known_sha256.get(path) for path in searched], local)


def _refuse_prokaryote(job_id, fasta_path, query_sig, receipt, progress):
    """Refuse a bacterial or archaeal upload (services/assembly_contamination.py,
    PROKARYOTE_POLICY). Asked only when no reference is close at the DNA level,
    so a eukaryote with a close reference never waits for it. A screen that
    cannot run decides nothing: the upload goes on to the protein tier."""
    if progress:
        progress(33, "No close reference at the DNA level: checking the genome is not bacterial or archaeal")
    with (receipt.stage("prokaryote_screen", **PROKARYOTE_POLICY) if receipt else nullcontext()) as stage:
        screen = prokaryote_screen(query_sig, Path(fasta_path).resolve().parent / "prokaryote_screen",
                                   settings.data_dir)
        if stage is not None:
            stage["result"] = screen
    logger.info("[%s] prokaryote screen: %s", job_id, screen)
    refusal = prokaryote_refusal(screen)
    if refusal:
        raise UploadRefused(refusal)


def _protein_tier(job_id, fasta_path, ranked, catalogue, receipt, progress):
    """Re-rank by proteome containment when no reference is close at the DNA
    level, the best ANI estimate below ``settings.protein_tier_below_ani`` or
    withheld (services/protein_tier.py). The upload is read again and its six-frame
    translation sketched; it takes about as long as the validation scan. Each
    offered reference's proteome is then scored against every other, for the
    rank the upload likely shares with it. A failure keeps the DNA ranking (or,
    in the rank step, the protein ranking without ranks) and is recorded in the
    receipt."""
    params = PROTEIN_TIER_POLICY["sketch"]
    proteomes = {}
    for cand in catalogue:
        path = _resolve_data_path(cand.proteome_signature_path) if cand.proteome_signature_path else None
        if path is not None and path.is_file():
            proteomes[cand.accession] = path
    tier = {"policy": PROTEIN_TIER_POLICY, "below_ani": settings.protein_tier_below_ani,
            "references": len(proteomes), "catalogue": len(catalogue)}
    if receipt:
        receipt.data["protein_tier"] = tier
    if not proteomes:
        tier["outcome"] = "skipped: no reference has a proteome sketch"
        return ranked
    if progress:
        progress(35, "No close reference at the DNA level: comparing translated proteins")
    fasta = Path(fasta_path).resolve()
    query_sig = fasta.parent / f"{fasta.name}.protein.sig.zip"
    accessions = sorted(proteomes)
    try:
        with receipt.stage("protein_tier_sketching", **params,
                           threads=settings.sourmash_protein_sketch_threads) if receipt else nullcontext():
            sketch = SequenceSketch(ksize=params["ksize"], scaled=params["scaled"],
                                    threads=settings.sourmash_protein_sketch_threads, moltype=params["moltype"])
            try:
                scan_assembly(fasta, sketch=sketch)
            except BaseException:
                sketch.close()
                raise
            sketch.save(query_sig, fasta)
        with receipt.stage("protein_tier_scoring", engine=search_engine(), references=len(accessions),
                           threads=settings.sourmash_search_threads) if receipt else nullcontext():
            matches = run_sourmash_search_many(str(query_sig), [str(proteomes[a]) for a in accessions],
                                               threads=settings.sourmash_search_threads)
    except Exception as exc:
        logger.warning("[%s] protein tier failed; the DNA ranking stands: %s", job_id, exc)
        tier["outcome"] = f"failed: {exc}"[:500]
        return ranked
    finally:
        query_sig.unlink(missing_ok=True)
    tier["outcome"] = "ranked"
    tier["upload_hashes"] = next((m.query_hashes for m in matches if m is not None), None)
    unscored = {cand.accession: MatchCandidate(rank=0, accession=cand.accession, score=0.0, above_threshold=False,
                                               estimated_ani=None, genome_name=cand.genome_name,
                                               common_name=cand.common_name, sequence_length=cand.sequence_length)
                for cand in catalogue}
    reranked = rerank(ranked, dict(zip(accessions, matches)), unscored)
    offered = [c.accession for c in reranked[: settings.precheck_candidate_count] if c.ranked_by == "protein"]
    lineages = {cand.accession: cand.lineage for cand in catalogue if cand.lineage and cand.accession in proteomes}
    if not offered or not lineages:
        return reranked
    try:
        with receipt.stage("protein_tier_ranks", references=len(offered)) if receipt else nullcontext():
            by_path = {str(proteomes[a].resolve()): a for a in accessions}
            found = containments_in([proteomes[a] for a in offered], [proteomes[a] for a in accessions],
                                    threads=settings.sourmash_search_threads)
            profiles = {by_path[target]: {by_path[ref]: value for ref, value in held.items()}
                        for target, held in found.items()}
    except Exception as exc:
        logger.warning("[%s] protein tier ranks failed; offering the ranking without them: %s", job_id, exc)
        tier["ranks"] = f"failed: {exc}"[:500]
        return reranked
    tier["ranks"] = "estimated"
    return with_ranks(reranked, profiles, lineages)


def _sequence_sketch(job_id: str) -> SequenceSketch | None:
    """A sketch for the validation scan to build, or None when sourmash cannot
    be loaded. Ranking then sketches the upload itself, and reports why that
    fails."""
    try:
        return SequenceSketch(ksize=settings.sourmash_ksize, scaled=settings.sourmash_scaled,
                              threads=settings.sourmash_sketch_threads)
    except Exception as exc:
        logger.warning("[%s] sourmash sketch could not be set up: %s", job_id, exc)
        return None


def _find_best_reference(
    job_id: str,
    fasta_path: Path,
    counts: tuple[int, int, int, int, int, int] | None = None,
) -> tuple[str | None, float]:
    """Return ``(reference_accession, similarity_score)`` or ``(None, best_score)``.

    Threshold-aware view of ``_rank_references``, kept so there is exactly one
    scoring implementation. ``best_score`` comes back even when nothing clears
    the threshold, so a caller can log how close the upload came.
    """
    ranked, _reason = _rank_references(job_id, fasta_path, counts=counts)
    if not ranked:
        return None, 0.0

    best = ranked[0]
    if best.above_threshold:
        return best.accession, best.score
    return None, best.score


def run(req: FileAnnotationRequest) -> PipelineResult:
    """Scan the FASTA, validate it, and rank the reference genomes.

    This is the entire submission pipeline. The result is a validation error, a
    reference match, or the ranking for Rails to select from.
    """
    job_id = req.job_id
    genome_fasta = Path(req.genome_file_path)

    out_dir = settings.uploads_dir / job_id
    out_dir.mkdir(parents=True, exist_ok=True)

    receipt = RunReceipt(out_dir / "matching.receipt.json",
        ["fasta_validation_statistics", "reference_catalogue_retrieval", "sourmash_sketching", "sourmash_scoring",
         "prokaryote_screen", "protein_tier_sketching", "protein_tier_scoring", "protein_tier_ranks"], job_id=job_id)
    receipt.data["software_versions"] = {"sourmash": package_version("sourmash")}
    receipt_outcome = "completed"
    emitter: _StatsEmitter | None = None
    sketch: SequenceSketch | None = None
    try:
        _progress(job_id, 3, "Validating uploaded genome")

        # Stream the counts as they accumulate for browser submissions (someone
        # is watching); for everything else one final update is enough. Either way
        # the stats land on the Job *before* the validation gates below, so a
        # rejection screen can show the numbers that explain it.
        with receipt.stage("fasta_validation_statistics"):
            if not genome_fasta.exists():
                raise FileNotFoundError(f"Genome file not found: {genome_fasta}")
            # The upload is sketched from the sequence this scan reads, rather
            # than read again. A rejected upload's sketch is dropped.
            sketch = _sequence_sketch(job_id)
            bytes_total = genome_fasta.stat().st_size
            if req.precheck:
                emitter = _StatsEmitter(job_id, 5, "Reading uploaded genome")
            counts = _scan_fasta(genome_fasta, on_stats=emitter, manifest_path=out_dir / "assembly.scan.json",
                                 sketch=sketch)
            if (out_dir / "assembly.scan.json").is_file():
                manifest = json.loads((out_dir / "assembly.scan.json").read_text())
                receipt.data["input"] = manifest["checksum"]
            stats = _scan_stats(counts, bytes_total, bytes_total, complete=True)
            if emitter is not None:
                emitter.close(final=stats)
                emitter = None
            else:
                rails_client.update_scan_progress(job_id, 8, "Read uploaded genome", stats)

            seq_len = counts[0]
            if seq_len < MIN_EUKARYOTIC_BP:
                raise ValueError(
                    f"Uploaded genome is ~{seq_len / 1_000_000:.1f} Mbp, below "
                    f"the minimum eukaryotic size of {MIN_EUKARYOTIC_BP // 1_000_000} Mbp. "
                    "EUGLID only supports eukaryotic genomes."
                )
            # The comparison reads a copy on this host's disk, made while the
            # scan has just read the upload into memory and the references
            # are scored.
            upload_copies.start(job_id, genome_fasta)

        _progress(job_id, 10, "Searching for similar reference genome")
        ranked, failure = _rank_references(
            job_id, genome_fasta, counts=counts,
            progress=lambda pct, step: _progress(job_id, pct, step), receipt=receipt, sketch=sketch,
        )

        if not ranked:
            raise ValueError(match_failure_message(failure))

        # Caller-forced reference (rake / admin). Skips the ranking hand-back;
        # scored if the accession happens to be among the candidates, 0.0 if not.
        if req.reference_accession:
            forced = req.reference_accession
            score = next((c.score for c in ranked if c.accession == forced), 0.0)
            return _matched(job_id, forced, score)

        if req.precheck:
            # --- hand the ranking back -------------------------------------
            # success=True but NOT finalizable: FileAnnotationJob must check
            # awaiting_confirmation (the contract's name for "ranking only")
            # and let ReferenceSelection store the candidates and select the
            # top one, rather than hand this to JobResultFinalizer.
            top = ranked[: settings.precheck_candidate_count]
            _progress(job_id, 60, f"Ranked {len(ranked)} references — selecting the closest")
            return PipelineResult(
                job_id=job_id, success=True,
                awaiting_confirmation=True,
                accession=top[0].accession,
                similarity_score=top[0].score,
                candidates=top,
                scan_stats=stats,
                genome=None,
            )

        # Ungated caller: take the best available reference regardless of score.
        # There is no fallback to pick instead.
        return _matched(job_id, ranked[0].accession, ranked[0].score)

    except Exception as exc:
        receipt_outcome = "failed"
        receipt.data["error"] = str(exc)[:1000]
        logger.exception("[%s] file-annotation preparation failed", job_id)
        return PipelineResult(job_id=job_id, success=False, error=str(exc))
    finally:
        receipt.finish(receipt_outcome)
        if emitter is not None:
            emitter.close()
        if sketch is not None:
            sketch.close()


def _matched(job_id: str, accession: str, score: float) -> PipelineResult:
    """Terminal result for an upload associated with an existing reference.

    The reference is already fully annotated, so no synthetic genome is
    persisted — Rails records the accession and queues the minimap2 comparison
    of the upload against it. The similarity rides along for the results page.
    """
    _progress(job_id, 60, f"Matched reference {accession} (sourmash similarity {score:.3f})")
    _progress(job_id, 95, "Match complete")
    return PipelineResult(
        job_id=job_id, success=True,
        accession=accession,
        similarity_score=score,
        genome=None,
    )
