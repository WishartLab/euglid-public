"""Submission comparisons, queued on disk and run by a worker apart from the web service.

A comparison can run for hours, longer than a deploy leaves any process alone.
The web service only queues one (POST /comparative/submissions), reports its
state (GET /comparative/submissions/{job_id}) and cancels it (POST
/comparative/submissions/{job_id}/cancel). A worker runs the queue, oldest
first, each comparison in a process of its own, so that stopping one stops
every tool it started.

One comparison runs at a time until its results are published. Its
completeness (compleasm) often finishes long after them, and runs on while the
worker starts the next comparison: at most COMPARISON_BACKGROUND_COMPLETENESS
of these at once, and never one for an upload larger than
COMPARISON_LARGE_UPLOAD_BYTES beside another such upload, which would not fit
in memory.

On the pipeline host the worker is its own systemd unit (comparison_worker.py,
COMPARISON_WORKER=external), started from the release link
``current/bioservice``. A deploy points that link at a new release. The worker
notices between comparisons: it starts no more, lets those running finish on
the code they started with, completeness included, then exits, and systemd
starts it on the new release. Anywhere else (development, a single host), the
web service runs the same loop in a thread (COMPARISON_WORKER=inline), which a
restart interrupts.

Each comparison is one JSON file, named by its job id, replaced atomically and
changed under a lock (the worker, the comparisons' processes and the web
service all write it):

    job_id, attempt   the Rails job, and which of its attempts this is
    state             queued | running | completed | failed | cancelled
    request           run_submission_comparison's keyword arguments
    results           once its results are published, which may be while it
                      still runs: completeness can finish after them
    result | error    once it finished
    process           the process running it: host, pid and the pid's start time
    interruptions     how often that process stopped while running it
    cancel_requested  cancelled while it runs: the worker stops it

A comparison whose process stopped (a restart, a reboot, the host running out
of memory) is queued again, up to MAX_INTERRUPTIONS times. After that it fails,
unless its results were published: then they stand, and only what was still
running (completeness) is given up. A comparison cancelled after its results
were published ends the same way.
"""
from __future__ import annotations

import fcntl
import json
import logging
import multiprocessing
import os
import re
import signal
import socket
import subprocess
import sys
import threading
import time
import uuid
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

from config import settings
from pipelines.refusals import UploadRefused

logger = logging.getLogger(__name__)

MAX_INTERRUPTIONS = 2
POLL_SECONDS = 2.0
SWEEP_SECONDS = 300.0
KEEP_FINISHED_DAYS = 30
# A comparison being stopped gets SIGTERM, which lets it stop its tools and
# clean up, then SIGKILL this long after.
STOP_GRACE_SECONDS = 30.0
FINISHED = ("completed", "failed", "cancelled")
_JOB_ID = re.compile(r"^[A-Za-z0-9_.-]{1,128}$")


def queue_dir() -> Path:
    return Path(settings.comparison_queue_dir or Path(settings.work_dir) / "comparison-queue")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _path(job_id: str) -> Path:
    if not _JOB_ID.match(job_id or ""):
        raise ValueError(f"Invalid job id {job_id!r}")
    return queue_dir() / f"{job_id}.json"


def read(job_id: str) -> dict | None:
    try:
        return json.loads(_path(job_id).read_text())
    except FileNotFoundError:
        return None


def _write(entry: dict) -> None:
    path = _path(entry["job_id"])
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")
    tmp.write_text(json.dumps(entry))
    tmp.replace(path)


@contextmanager
def _locked():
    """Serialize claims and queueing between processes on this host."""
    directory = queue_dir()
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def _update(job_id: str, drop=(), **changes) -> dict | None:
    """Merge ``changes`` into the entry as it stands, without the ``drop``
    keys; the entry, or None when there is none."""
    with _locked():
        entry = read(job_id)
        if entry is not None:
            entry.update(changes)
            for key in drop:
                entry.pop(key, None)
            _write(entry)
        return entry


def _start_time(pid: int) -> str | None:
    """The pid's start time, so a reused pid is told apart: clock ticks since boot
    on Linux, and where there is no /proc (macOS in development) the start time
    ps reports, in one locale and time zone so every process reads it alike."""
    if sys.platform.startswith("linux"):
        try:
            return Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[19]
        except (OSError, IndexError):
            return None
    try:
        ps = subprocess.run(["ps", "-o", "lstart=", "-p", str(pid)], capture_output=True, text=True,
                            timeout=10, env={**os.environ, "LC_ALL": "C", "TZ": "UTC"})
    except (OSError, subprocess.SubprocessError):
        return None
    return ps.stdout.strip() or None


def _this_process() -> dict:
    return {"host": socket.gethostname(), "pid": os.getpid(), "started": _start_time(os.getpid())}


def _alive(process: dict | None) -> bool:
    if not process or process.get("host") != socket.gethostname():
        return False
    started = _start_time(process["pid"])
    return started is not None and started == process.get("started")


def enqueue(job_id: str, request: dict, attempt: int = 1) -> dict:
    """Queue attempt ``attempt`` of a job's comparison; the entry as it stands.

    Repeating a request changes nothing: an entry for this attempt or a later
    one stays as it is, and one still queued or running is never replaced."""
    with _locked():
        current = read(job_id)
        if current and (current["attempt"] >= attempt or current["state"] in ("queued", "running")):
            return current
        entry = {"job_id": job_id, "attempt": attempt, "state": "queued", "request": request,
                 "queued_at": _now(), "interruptions": 0}
        _write(entry)
        return entry


def status(job_id: str) -> dict:
    """What Rails polls: the entry without its request, plus whether its process
    is alive (running) or how many comparisons are ahead of it (queued)."""
    entry = read(job_id)
    if entry is None:
        return {"job_id": job_id, "state": "unknown"}
    report = {key: value for key, value in entry.items() if key not in ("request", "process")}
    if entry["state"] == "running":
        report["worker_alive"] = _alive(entry.get("process"))
    elif entry["state"] == "queued":
        entries = _entries()
        queued = sorted((e for e in entries if e["state"] == "queued"), key=lambda e: e["queued_at"])
        report["ahead"] = (sum(1 for e in queued if e["queued_at"] < entry["queued_at"])
                           + _in_the_way(queued[0], [e for e in entries if e["state"] == "running"]))
    return report


def cancel(job_id: str) -> dict:
    """Cancel a comparison; its status. One still queued never runs. One running
    is stopped by the worker within a few seconds, and is cancelled once it has.
    A finished one stays as it is."""
    with _locked():
        entry = read(job_id)
        if entry and entry["state"] == "queued":
            entry.update(state="cancelled", finished_at=_now())
            _write(entry)
        elif entry and entry["state"] == "running" and not entry.get("cancel_requested"):
            entry.update(cancel_requested=True, cancel_requested_at=_now())
            _write(entry)
    return status(job_id)


def _entries() -> list[dict]:
    entries = []
    for path in queue_dir().glob("*.json"):
        try:
            entries.append(json.loads(path.read_text()))
        except (OSError, ValueError):
            continue
    return entries


def _large(entry: dict) -> bool:
    try:
        size = Path(entry["request"]["upload_fasta_path"]).stat().st_size
    except (KeyError, TypeError, OSError):
        return False
    return size > settings.comparison_large_upload_bytes


def _in_the_way(candidate: dict, running: list[dict]) -> int:
    """How many running comparisons must publish their results or finish
    before ``candidate`` can start: any whose results are not out yet, and of
    those finishing their completeness, the large ones beside a large
    candidate and as many as exceed the background allowance."""
    finishing = [e for e in running if e.get("results")]
    large = [e for e in finishing if _large(e)] if finishing and _large(candidate) else []
    over = max(0, len(finishing) - len(large) - max(0, settings.comparison_background_completeness))
    return len(running) - len(finishing) + len(large) + over


def _stopped(entry: dict) -> str | None:
    """Settle a comparison whose process stopped while it was running: cancelled,
    queued again, or failed. Returns the reason to record when completeness is
    given up because its results stand."""
    entry.pop("process", None)
    if entry.get("cancel_requested"):
        if entry.get("results"):
            entry.update(state="completed", result=entry["results"], finished_at=_now())
            return "The comparison was cancelled before completeness finished"
        entry.update(state="cancelled", finished_at=_now())
        logger.info("Comparison %s cancelled", entry["job_id"])
        return None
    entry["interruptions"] = entry.get("interruptions", 0) + 1
    detail = (f"The comparison was interrupted {entry['interruptions']} times: the worker running it "
              "stopped (a restart, a reboot, or the host running out of memory)")
    if entry["interruptions"] > MAX_INTERRUPTIONS and entry.get("results"):
        entry.update(state="completed", result=entry["results"], finished_at=_now())
        return detail
    if entry["interruptions"] > MAX_INTERRUPTIONS:
        entry.update(state="failed", finished_at=_now(), error={"status": 500, "type": "Interrupted", "detail": detail})
    else:
        entry["state"] = "queued"
        logger.warning("Comparison %s was interrupted; queued again (%d of %d)",
                       entry["job_id"], entry["interruptions"], MAX_INTERRUPTIONS)
    return None


def _give_up_completeness(entry: dict, reason: str | None, abandon) -> None:
    if reason is None or abandon is None:
        return
    try:
        abandon(entry["request"], reason)
    except Exception:  # the results stand however this ends
        logger.exception("Could not record what %s left unfinished", entry["job_id"])


def recover(abandon=None) -> None:
    """Settle what a stopped worker left running; prune old finished entries.

    ``abandon(request, reason)`` records, in a comparison given up after its
    results were published, that what was still running will not finish."""
    given_up = []
    with _locked():
        cutoff = time.time() - KEEP_FINISHED_DAYS * 86400
        for entry in _entries():
            if entry["state"] == "running" and not _alive(entry.get("process")):
                given_up.append((entry, _stopped(entry)))
                _write(entry)
            elif entry["state"] in FINISHED:
                path = _path(entry["job_id"])
                if path.stat().st_mtime < cutoff:
                    path.unlink(missing_ok=True)
    for entry, reason in given_up:
        _give_up_completeness(entry, reason, abandon)


def _claim() -> dict | None:
    """The oldest queued comparison, marked running in this process, when no
    running comparison is in its way."""
    with _locked():
        entries = _entries()
        queued = sorted((e for e in entries if e["state"] == "queued"), key=lambda e: e["queued_at"])
        if not queued or _in_the_way(queued[0], [e for e in entries if e["state"] == "running"]):
            return None
        entry = queued[0]
        entry.update(state="running", started_at=_now(), process=_this_process())
        _write(entry)
        return entry


def _error(exc: Exception) -> dict:
    """The failure as the synchronous endpoint used to answer it. A refusal
    (pipelines/refusals.py) is 422: its detail is written for the submitter,
    and Rails does not run the comparison again."""
    if isinstance(exc, UploadRefused):
        status_code, detail = 422, str(exc)
    elif isinstance(exc, ValueError):
        status_code, detail = 400, str(exc)
    elif isinstance(exc, FileNotFoundError):
        status_code, detail = 502, f"Upstream data missing: {exc}"
    elif isinstance(exc, TimeoutError):
        status_code, detail = 504, str(exc)
    else:
        status_code, detail = 500, str(exc)
    return {"status": status_code, "type": type(exc).__name__, "detail": detail[:4000]}


def _summary(result) -> dict:
    return {"cache_key": result.cache_key, "alignment_count": result.alignment_count,
            "duration_seconds": result.duration_seconds, "cached": result.cached}


def _run(runner, entry: dict) -> None:
    """Run a claimed comparison in this process and record how it ended.

    The runner calls ``on_results(result)`` once the results are published;
    the entry shows them while the comparison still runs."""
    job_id = entry["job_id"]
    entry = _update(job_id, process=_this_process())
    logger.info("Comparison %s (attempt %d) started", job_id, entry["attempt"])

    def on_results(result):
        _update(job_id, results=_summary(result), results_at=_now())
        logger.info("Comparison %s published its results", job_id)

    try:
        result = runner(**entry["request"], on_results=on_results)
        ending = {"state": "completed", "result": _summary(result)}
    except Exception as exc:  # the comparison's failure, reported to Rails
        logger.exception("Comparison %s failed", job_id)
        ending = {"state": "failed", "error": _error(exc)}
    _update(job_id, drop=("process",), finished_at=_now(), **ending)
    logger.info("Comparison %s %s", job_id, ending["state"])


def run_next(runner) -> bool:
    """Run the oldest queued comparison in this process, when no running
    comparison is in its way; False when none started."""
    entry = _claim()
    if entry is None:
        return False
    _run(runner, entry)
    return True


def _exit(*_signal_args):
    raise SystemExit(0)


def _process(runner, entry: dict) -> None:
    """A comparison's own process, in a session of its own: stopping it reaches
    every tool it started, and SIGTERM ends it through its cleanup (compleasm,
    in a session of its own too, is stopped there)."""
    os.setsid()
    signal.signal(signal.SIGTERM, _exit)
    _run(runner, entry)


def _start(runner, entry: dict):
    # Forked, so the process runs the code this worker loaded, whatever a
    # deploy has put in place since.
    process = multiprocessing.get_context("fork").Process(
        target=_process, args=(runner, entry), name=f"comparison-{entry['job_id']}")
    process.start()
    return process


def _kill(process, sig) -> None:
    try:
        os.killpg(process.pid, sig)
    except ProcessLookupError:  # not yet in its own session, or gone
        try:
            os.kill(process.pid, sig)
        except ProcessLookupError:
            pass


def _stop(process) -> None:
    """SIGTERM, then SIGKILL once STOP_GRACE_SECONDS have passed."""
    first = getattr(process, "stop_requested", None)
    if first is None:
        process.stop_requested = time.monotonic()
        _kill(process, signal.SIGTERM)
    elif time.monotonic() - first >= STOP_GRACE_SECONDS:
        _kill(process, signal.SIGKILL)


def _tend(children: dict, abandon) -> None:
    """Stop the comparisons cancelled while they run, and settle those whose
    process ended without recording how."""
    for job_id, process in list(children.items()):
        if process.is_alive():
            if (read(job_id) or {}).get("cancel_requested"):
                _stop(process)
            continue
        process.join()
        del children[job_id]
        with _locked():
            entry = read(job_id)
            if entry is None or entry["state"] != "running":
                continue
            reason = _stopped(entry)
            _write(entry)
        _give_up_completeness(entry, reason, abandon)


def _stop_all(children: dict) -> None:
    """Stop the comparisons still running as the worker stops; recover settles
    them when a worker next starts."""
    for process in children.values():
        _kill(process, signal.SIGTERM)
    deadline = time.monotonic() + STOP_GRACE_SECONDS
    for process in children.values():
        process.join(max(0.0, deadline - time.monotonic()))
        if process.is_alive():
            _kill(process, signal.SIGKILL)
            process.join()


def _sweep(sweep) -> None:
    if sweep is None:
        return
    try:
        sweep(frozenset(e["job_id"] for e in _entries() if e["state"] in ("queued", "running")))
    except Exception:  # housekeeping never stops the queue
        logger.exception("Sweeping after the comparisons failed")


def work(stop: threading.Event, runner, *, release_link: Path | None = None, abandon=None, sweep=None) -> None:
    """Run the queue until ``stop`` is set, or until ``release_link`` points at
    another release than the one this worker started from and the comparisons
    it started have finished. ``abandon`` is recover's. ``sweep(active)``
    removes what the comparisons no longer need, given the job ids still
    queued or running, at start and every SWEEP_SECONDS."""
    started_from = release_link.resolve() if release_link else None
    recover(abandon)
    children = {}
    moved = False
    swept = None
    try:
        while not stop.is_set():
            if swept is None or time.monotonic() - swept >= SWEEP_SECONDS:
                _sweep(sweep)
                swept = time.monotonic()
            _tend(children, abandon)
            if started_from is not None and release_link.resolve() != started_from:
                if not children:
                    logger.info("A new release is in place (%s); exiting to restart on it", release_link.resolve())
                    return
                if not moved:
                    moved = True
                    logger.info("A new release is in place (%s); exiting once %d running comparisons finish",
                                release_link.resolve(), len(children))
            elif (entry := _claim()) is not None:
                children[entry["job_id"]] = _start(runner, entry)
                continue
            stop.wait(POLL_SECONDS)
    finally:
        _stop_all(children)
