"""Helixer predictions, queued on disk and run by a worker on the pipeline
host, each as a Hugging Face Job (tools/helixer.py).

The comparison queue's pattern (services/comparison_queue.py): the web service
only queues a prediction (POST /helixer/submissions), reports its state (GET
/helixer/submissions/{job_id}) and cancels it (POST
/helixer/submissions/{job_id}/cancel). A worker runs the queue, oldest first,
each prediction in a process of its own that starts and follows its Job. At
most HELIXER_GPU_SLOTS run at once (default 2): each Job is billed, so this
bounds what Helixer costs per hour.

Each prediction is one JSON file named by its job id, replaced atomically and
changed under a lock:

    job_id, attempt   the Rails job, and which of its attempts this is
    state             queued | running | completed | failed | cancelled
    request           run_prediction's keyword arguments
    result | error    once it finished
    process           the process running it: host, pid and the pid's start time
    remote            the run on Hugging Face: its bucket folder, its Job, the
                      GPU type, and the step the page shows
    interruptions     how often that process stopped before a Job existed
    cancel_requested  cancelled while it runs: the worker stops it

A prediction whose process stopped (a restart, a deploy, a reboot) is queued
again. With a Job recorded, the next process follows that Job, which kept
running, and nothing is counted. Without one, the stop counts as an
interruption, and a prediction interrupted more than MAX_INTERRUPTIONS times
fails. A cancelled prediction's Job is cancelled and its files removed.

As it starts and every SWEEP_SECONDS, the worker also deletes from Hugging Face
whatever an ended prediction left there, the genome included (tools/helixer.py,
sweep), so a deletion that failed is repeated until it succeeds.
"""
from __future__ import annotations

import fcntl
import json
import logging
import multiprocessing
import os
import signal
import threading
import time
import uuid
from contextlib import contextmanager
from pathlib import Path

from config import settings
# The process bookkeeping is the comparison queue's, so both queues tell a
# reused pid apart, and stop a run with every tool it started, the same way.
from services.comparison_queue import _JOB_ID, _alive, _error, _exit, _kill, _now, _this_process

logger = logging.getLogger(__name__)

MAX_INTERRUPTIONS = 2
POLL_SECONDS = 5.0
SWEEP_SECONDS = 600.0
KEEP_FINISHED_DAYS = 30
STOP_GRACE_SECONDS = 30.0
FINISHED = ("completed", "failed", "cancelled")


def queue_dir() -> Path:
    return Path(settings.helixer_queue_dir or Path(settings.work_dir) / "helixer-queue")


def slots() -> int:
    return max(1, int(settings.helixer_gpu_slots or 1))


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
    directory = queue_dir()
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / ".lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def _update(job_id: str, drop=(), **changes) -> dict | None:
    with _locked():
        entry = read(job_id)
        if entry is not None:
            entry.update(changes)
            for key in drop:
                entry.pop(key, None)
            _write(entry)
        return entry


def _entries() -> list[dict]:
    entries = []
    for path in queue_dir().glob("*.json"):
        try:
            entries.append(json.loads(path.read_text()))
        except (OSError, ValueError):
            continue
    return entries


def enqueue(job_id: str, request: dict, attempt: int = 1) -> dict:
    """Queue attempt ``attempt``; the entry as it stands. Repeating a request
    changes nothing: an entry for this attempt or a later one stays, and one
    still queued or running is never replaced."""
    with _locked():
        current = read(job_id)
        if current and (current["attempt"] >= attempt or current["state"] in ("queued", "running")):
            return current
        entry = {"job_id": job_id, "attempt": attempt, "state": "queued", "request": request,
                 "queued_at": _now(), "interruptions": 0}
        _write(entry)
        return entry


def status(job_id: str) -> dict:
    """What Rails polls: the entry without its request and process, plus
    whether its process is alive (running) or how many predictions must
    finish before it starts (queued)."""
    entry = read(job_id)
    if entry is None:
        return {"job_id": job_id, "state": "unknown"}
    report = {key: value for key, value in entry.items() if key not in ("request", "process")}
    if entry["state"] == "running":
        report["worker_alive"] = _alive(entry.get("process"))
        report["step"] = (entry.get("remote") or {}).get("step")
    elif entry["state"] == "queued":
        entries = _entries()
        earlier = sum(1 for e in entries if e["state"] == "queued" and e["queued_at"] < entry["queued_at"])
        running = sum(1 for e in entries if e["state"] == "running")
        report["ahead"] = earlier + max(0, running - slots() + 1)
    return report


def cancel(job_id: str) -> dict:
    """One still queued never runs (a Job it already had, from before a
    restart, is cancelled); one running is stopped by the worker within a few
    seconds and is cancelled once it has; a finished one stays."""
    cancelled = None
    with _locked():
        entry = read(job_id)
        if entry and entry["state"] == "queued":
            entry.update(state="cancelled", finished_at=_now())
            _write(entry)
            cancelled = entry
        elif entry and entry["state"] == "running" and not entry.get("cancel_requested"):
            entry.update(cancel_requested=True, cancel_requested_at=_now())
            _write(entry)
    _cancel_remote(cancelled)
    return status(job_id)


def _attached(entry: dict | None) -> bool:
    """Whether a Hugging Face Job exists for it, which goes on without the
    process that started it."""
    return bool(((entry or {}).get("remote") or {}).get("job_id"))


def _cancel_remote(entry: dict | None) -> None:
    """Cancel a cancelled prediction's Job and remove its files (outside the
    queue's lock: it asks Hugging Face)."""
    remote = (entry or {}).get("remote")
    if entry and entry.get("state") == "cancelled" and remote:
        from tools import helixer
        helixer.cancel(remote)


def _in_use(run: str) -> bool | None:
    """Whether a run folder (``<job id>-<random>``) still serves its prediction;
    None when this queue has no record of that job."""
    try:
        entry = read(run.rpartition("-")[0])
    except ValueError:
        return None
    if entry is None:
        return None
    return entry["state"] not in FINISHED and (entry.get("remote") or {}).get("run") == run


def _sweep() -> None:
    from tools import helixer
    try:
        helixer.sweep(_in_use)
    except Exception:  # never at the cost of the predictions the worker runs
        logger.exception("The sweep of Helixer's run folders failed")


def counts() -> dict:
    found = {"queued": 0, "running": 0}
    for entry in _entries():
        if entry["state"] in found:
            found[entry["state"]] += 1
    return found


def _stopped(entry: dict) -> None:
    """Settle a prediction whose process stopped while running it."""
    entry.pop("process", None)
    if entry.get("cancel_requested"):
        entry.update(state="cancelled", finished_at=_now())
        return
    if _attached(entry):
        entry["state"] = "queued"
        entry["detached"] = entry.get("detached", 0) + 1
        logger.info("Helixer prediction %s: its worker stopped; queued to follow Job %s again", entry["job_id"],
                    entry["remote"]["job_id"])
        return
    entry["interruptions"] = entry.get("interruptions", 0) + 1
    if entry["interruptions"] > MAX_INTERRUPTIONS:
        entry.update(state="failed", finished_at=_now(), error={
            "status": 500, "type": "Interrupted",
            "detail": f"Helixer was interrupted {entry['interruptions']} times: the worker running it stopped "
                      "(a restart, a reboot, or the host running out of memory)"})
    else:
        entry["state"] = "queued"
        logger.warning("Helixer prediction %s was interrupted; queued again (%d of %d)",
                       entry["job_id"], entry["interruptions"], MAX_INTERRUPTIONS)


def recover() -> None:
    """Settle what a stopped worker left running; prune old finished entries."""
    settled = []
    with _locked():
        cutoff = time.time() - KEEP_FINISHED_DAYS * 86400
        for entry in _entries():
            if entry["state"] == "running" and not _alive(entry.get("process")):
                _stopped(entry)
                _write(entry)
                settled.append(entry)
            elif entry["state"] in FINISHED:
                path = _path(entry["job_id"])
                if path.stat().st_mtime < cutoff:
                    path.unlink(missing_ok=True)
    for entry in settled:
        _cancel_remote(entry)


def _claim() -> dict | None:
    """The oldest queued prediction, marked running, while a GPU slot is free."""
    with _locked():
        entries = _entries()
        if sum(1 for e in entries if e["state"] == "running") >= slots():
            return None
        queued = sorted((e for e in entries if e["state"] == "queued"), key=lambda e: e["queued_at"])
        if not queued:
            return None
        entry = queued[0]
        entry.update(state="running", started_at=_now(), process=_this_process())
        _write(entry)
        return entry


def _run(runner, entry: dict) -> None:
    job_id = entry["job_id"]
    entry = _update(job_id, process=_this_process())
    logger.info("Helixer prediction %s (attempt %d) %s", job_id, entry["attempt"],
                "following its Job again" if _attached(entry) else "started")

    def record(remote: dict) -> None:
        _update(job_id, remote=remote)
    try:
        ending = {"state": "completed",
                  "result": runner(**entry["request"], remote=entry.get("remote"), record=record)}
    except Exception as exc:  # the prediction's failure, reported to Rails
        logger.exception("Helixer prediction %s failed", job_id)
        ending = {"state": "failed", "error": _error(exc)}
    _update(job_id, drop=("process",), finished_at=_now(), **ending)
    logger.info("Helixer prediction %s %s", job_id, ending["state"])


def run_next(runner) -> bool:
    """Run the oldest queued prediction in this process; False when none started."""
    entry = _claim()
    if entry is None:
        return False
    _run(runner, entry)
    return True


def _process(runner, entry: dict) -> None:
    os.setsid()
    signal.signal(signal.SIGTERM, _exit)
    _run(runner, entry)


def _start(runner, entry: dict):
    process = multiprocessing.get_context("fork").Process(
        target=_process, args=(runner, entry), name=f"helixer-{entry['job_id']}")
    process.start()
    return process


def _stop(process) -> None:
    first = getattr(process, "stop_requested", None)
    if first is None:
        process.stop_requested = time.monotonic()
        _kill(process, signal.SIGTERM)
    elif time.monotonic() - first >= STOP_GRACE_SECONDS:
        _kill(process, signal.SIGKILL)


def _tend(children: dict) -> None:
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
            _stopped(entry)
            _write(entry)
        _cancel_remote(entry)


def _stop_all(children: dict) -> None:
    for process in children.values():
        _kill(process, signal.SIGTERM)
    deadline = time.monotonic() + STOP_GRACE_SECONDS
    for process in children.values():
        process.join(max(0.0, deadline - time.monotonic()))
        if process.is_alive():
            _kill(process, signal.SIGKILL)
            process.join()


def _detach(children: dict) -> None:
    """Stop the processes following Jobs and queue their predictions to be
    followed again by the next worker; the Jobs go on."""
    _stop_all(children)
    for job_id in list(children):
        with _locked():
            entry = read(job_id)
            if entry is not None and entry["state"] == "running":
                _stopped(entry)
                _write(entry)
        _cancel_remote(entry)
        del children[job_id]


def work(stop: threading.Event, runner, *, release_link: Path | None = None) -> None:
    """Run the queue until ``stop`` is set, or until ``release_link`` points at
    another release: at once when every running prediction has its Job (the
    next worker follows them), else once the others have finished."""
    started_from = release_link.resolve() if release_link else None
    recover()
    children = {}
    moved = False
    swept = None
    try:
        while not stop.is_set():
            _tend(children)
            if swept is None or time.monotonic() - swept >= SWEEP_SECONDS:
                _sweep()
                swept = time.monotonic()
            if started_from is not None and release_link.resolve() != started_from:
                if all(_attached(read(job_id)) for job_id in children):
                    if children:
                        logger.info("A new release is in place; leaving %d Hugging Face Jobs to the next worker",
                                    len(children))
                        _detach(children)
                    logger.info("A new release is in place (%s); exiting to restart on it", release_link.resolve())
                    return
                if not moved:
                    moved = True
                    logger.info("A new release is in place; exiting once %d predictions have their Jobs or "
                                "finish", len(children))
            elif (entry := _claim()) is not None:
                children[entry["job_id"]] = _start(runner, entry)
                continue
            stop.wait(POLL_SECONDS)
    finally:
        _stop_all(children)
