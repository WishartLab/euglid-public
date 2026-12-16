"""Submission comparisons queued on disk: idempotent queueing, the worker's run,
completeness running on beside the next comparison, cancelling, recovery after
a worker stopped, and the reload on a new release."""
import json
import os
import signal
import socket
import subprocess
import threading
import time
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

import pytest
from fastapi import HTTPException

import main
from config import settings
from schemas import ComparativeJobRequest, ComparisonSubmissionRequest
from pipelines.refusals import UploadRefused
from services import comparison_queue as cq


@pytest.fixture(autouse=True)
def queue(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "comparison_queue_dir", tmp_path / "queue")
    return tmp_path / "queue"


def _result(**overrides):
    return SimpleNamespace(**{"cache_key": "user_j1", "alignment_count": 7, "duration_seconds": 1.5,
                              "cached": False, **overrides})


def test_queueing_again_changes_nothing_until_a_later_attempt_after_a_failure():
    first = cq.enqueue("j1", {"job_id": "j1"}, attempt=1)
    assert first["state"] == "queued"
    assert cq.enqueue("j1", {"job_id": "j1", "other": True}, attempt=1) == first
    # a later attempt never replaces one still waiting or running
    assert cq.enqueue("j1", {"job_id": "j1"}, attempt=2) == first

    def broken(**request):
        raise RuntimeError("minimap2 failed (rc=-9)")
    assert cq.run_next(broken)
    assert cq.status("j1")["state"] == "failed"
    assert cq.enqueue("j1", {"job_id": "j1"}, attempt=1)["state"] == "failed"
    again = cq.enqueue("j1", {"job_id": "j1"}, attempt=2)
    assert (again["state"], again["attempt"]) == ("queued", 2)


def test_the_worker_runs_the_oldest_first_and_reports_results():
    seen = []
    cq.enqueue("a", {"job_id": "a"})
    cq.enqueue("b", {"job_id": "b"})
    assert cq.status("b")["ahead"] == 1

    def runner(**request):
        seen.append(request["job_id"])
        assert cq.status(request["job_id"])["worker_alive"] is True
        return _result(cache_key=f"user_{request['job_id']}")
    assert cq.run_next(runner) and cq.run_next(runner) and not cq.run_next(runner)
    assert seen == ["a", "b"]
    done = cq.status("a")
    assert done["state"] == "completed" and done["result"]["cache_key"] == "user_a"
    assert "request" not in done and "process" not in done and done["finished_at"]


@pytest.mark.parametrize("error,status,detail", [
    (RuntimeError("minimap2 failed (rc=-9)"), 500, "minimap2 failed (rc=-9)"),
    (FileNotFoundError("reference_genes.jsonl"), 502, "Upstream data missing: reference_genes.jsonl"),
    (ValueError("No assembly alignments found"), 400, "No assembly alignments found"),
    (UploadRefused("No assembly alignments found between your genome and the selected reference"), 422,
     "No assembly alignments found between your genome and the selected reference"),
])
def test_a_failure_keeps_the_answer_the_endpoint_used_to_give(error, status, detail):
    cq.enqueue("j1", {"job_id": "j1"})

    def runner(**request):
        raise error
    cq.run_next(runner)
    assert cq.status("j1")["error"] == {"status": status, "type": type(error).__name__, "detail": detail}


def _left_running(job_id, interruptions=0):
    cq.enqueue(job_id, {"job_id": job_id})
    entry = cq.read(job_id)
    # a worker that has since stopped: this host, a pid that started at another time
    entry.update(state="running", interruptions=interruptions,
                 process={"host": socket.gethostname(), "pid": os.getpid(), "started": "-1"})
    cq._write(entry)


def test_a_comparison_left_by_a_stopped_worker_is_queued_again_then_failed():
    _left_running("j1")
    assert cq.status("j1")["worker_alive"] is False
    cq.recover()
    entry = cq.read("j1")
    assert entry["state"] == "queued" and entry["interruptions"] == 1 and "process" not in entry

    _left_running("j2", interruptions=cq.MAX_INTERRUPTIONS)
    cq.recover()
    failed = cq.status("j2")
    assert failed["state"] == "failed" and failed["error"]["type"] == "Interrupted"


def test_results_published_while_the_comparison_runs_are_reported():
    cq.enqueue("j1", {"job_id": "j1"})

    def runner(on_results, **request):
        on_results(_result())
        running = cq.status("j1")
        assert running["state"] == "running" and running["worker_alive"] is True
        assert running["results"]["cache_key"] == "user_j1"
        return _result(duration_seconds=9.0)
    assert cq.run_next(runner)
    done = cq.status("j1")
    assert done["state"] == "completed" and done["result"]["duration_seconds"] == 9.0


def test_a_comparison_whose_results_were_out_completes_when_it_keeps_stopping():
    _left_running("j1", interruptions=cq.MAX_INTERRUPTIONS)
    entry = cq.read("j1")
    entry["results"] = {"cache_key": "user_j1", "alignment_count": 7, "duration_seconds": 1.5, "cached": False}
    cq._write(entry)
    abandoned = []
    cq.recover(lambda request, reason: abandoned.append((request["job_id"], reason)))
    done = cq.status("j1")
    assert done["state"] == "completed" and done["result"] == entry["results"] and "error" not in done
    assert abandoned == [("j1", "The comparison was interrupted 3 times: the worker running it stopped "
                                "(a restart, a reboot, or the host running out of memory)")]

    _left_running("j2", interruptions=cq.MAX_INTERRUPTIONS)
    entry = cq.read("j2")
    entry["results"] = {"cache_key": "user_j2"}
    cq._write(entry)
    def broken(request, reason):
        raise OSError("the result was deleted")
    cq.recover(broken)
    assert cq.status("j2")["state"] == "completed"


def test_recovery_leaves_a_comparison_its_worker_is_still_running():
    cq.enqueue("j1", {"job_id": "j1"})
    assert cq._claim()["job_id"] == "j1"  # this process is the worker
    cq.recover()
    assert cq.read("j1")["state"] == "running"


def test_the_worker_finishes_its_comparison_then_exits_for_a_new_release(tmp_path):
    for name in ("release_a", "release_b"):
        (tmp_path / name / "bioservice").mkdir(parents=True)
    link = tmp_path / "current"
    link.symlink_to(tmp_path / "release_a")
    cq.enqueue("a", {"job_id": "a"})
    cq.enqueue("b", {"job_id": "b"})

    def runner(**request):
        # a deploy moves the link while the comparison runs
        link.unlink()
        link.symlink_to(tmp_path / "release_b")
        return _result()
    cq.work(threading.Event(), runner, release_link=link / "bioservice")
    assert cq.read("a")["state"] == "completed"
    assert cq.read("b")["state"] == "queued"  # left for the worker on the new release


def test_an_idle_worker_stops_when_told():
    stop = threading.Event()
    thread = threading.Thread(target=cq.work, args=(stop, lambda **_: pytest.fail("nothing is queued")))
    thread.start()
    stop.set()
    thread.join(timeout=10)
    assert not thread.is_alive()


def test_the_worker_sweeps_given_what_is_still_queued_or_running():
    _queue("a", "b", "c")
    assert cq._claim()["job_id"] == "a"  # running in this process, so b waits
    cq.cancel("c")
    swept = []
    stop = threading.Event()

    def sweep(active):
        swept.append(active)
        stop.set()
    cq.work(stop, lambda **_: pytest.fail("nothing starts"), sweep=sweep)
    assert swept == [frozenset({"a", "b"})]
    assert _state("b") == "queued"


def test_finished_entries_are_pruned_after_a_month(queue):
    cq.enqueue("old", {"job_id": "old"})
    cq.run_next(lambda **_: _result())
    os.utime(queue / "old.json", (0, 0))
    cq.recover()
    assert cq.read("old") is None


def _request(**overrides):
    return ComparisonSubmissionRequest(**{
        "target_accession": "GCF_000000001.1", "query_accession": "user_j1", "job_id": "j1",
        "query_fasta_path": "/data/upload.fa", "reference_fasta_path": "/data/ref.fa",
        "reference_fai_path": "/data/ref.fa.fai", "reference_genes_path": "/data/genes.jsonl",
        "reference_proteins_path": "/data/proteins.faa", "reference_signature_path": "/data/genome.sig",
        "reference_provenance": {"annotation_release": "x"},
        "out_dir": "/data/uploads/j1", "pipeline_parameters": {"preset": "asm5"}, **overrides})


def test_the_endpoint_queues_the_comparison_with_its_reference_artifacts():
    secret = main.settings.bio_service_secret
    answer = main.queue_submission_comparison(_request(attempt=2), x_bio_service_secret=secret)
    assert answer["state"] == "queued" and answer["attempt"] == 2 and "request" not in answer
    assert cq.read("j1")["request"] == {
        "reference_accession": "GCF_000000001.1", "upload_fasta_path": "/data/upload.fa",
        "reference_fasta_path": "/data/ref.fa", "reference_fai_path": "/data/ref.fa.fai",
        "reference_genes_path": "/data/genes.jsonl", "reference_proteins_path": "/data/proteins.faa",
        "reference_signature_path": "/data/genome.sig",
        "reference_provenance": {"annotation_release": "x"}, "job_id": "j1", "out_dir": "/data/uploads/j1",
        "force_rebuild": False, "pipeline_parameters": {"preset": "asm5"}}
    assert main.submission_comparison_status("j1", x_bio_service_secret=secret)["state"] == "queued"
    assert main.submission_comparison_status("j2", x_bio_service_secret=secret) == {"job_id": "j2", "state": "unknown"}


def test_the_endpoint_cancels_a_queued_comparison():
    secret = main.settings.bio_service_secret
    main.queue_submission_comparison(_request(), x_bio_service_secret=secret)
    assert main.cancel_submission_comparison("j1", x_bio_service_secret=secret)["state"] == "cancelled"
    assert main.cancel_submission_comparison("j2", x_bio_service_secret=secret)["state"] == "unknown"


@pytest.mark.parametrize("call", [
    lambda secret: main.queue_submission_comparison(_request(query_fasta_path=None), x_bio_service_secret=secret),
    lambda secret: main.submission_comparison_status("../etc", x_bio_service_secret=secret),
    lambda secret: main.cancel_submission_comparison("../etc", x_bio_service_secret=secret),
    lambda secret: main.comparative_jobs(ComparativeJobRequest(target_accession="GCF_000000001.1",
                                                               query_accession="user_j1",
                                                               query_fasta_path="/data/upload.fa"),
                                         x_bio_service_secret=secret),
])
def test_bad_requests_are_refused(call):
    with pytest.raises(HTTPException) as error:
        call(main.settings.bio_service_secret)
    assert error.value.status_code == 400


# The worker below runs each comparison in a forked process: runners signal
# through files, and the tests wait on the queue's own files.

@pytest.fixture
def fast(monkeypatch):
    monkeypatch.setattr(cq, "POLL_SECONDS", 0.05)
    monkeypatch.setattr(cq, "STOP_GRACE_SECONDS", 2.0)


def _until(predicate, timeout=20.0):
    deadline = time.monotonic() + timeout
    while not predicate():
        if time.monotonic() > deadline:
            raise AssertionError("timed out waiting")
        time.sleep(0.05)


def _state(job_id):
    return (cq.read(job_id) or {}).get("state")


@contextmanager
def _working(runner, **kwargs):
    stop = threading.Event()
    thread = threading.Thread(target=cq.work, args=(stop, runner), kwargs=kwargs, daemon=True)
    thread.start()
    try:
        yield thread
    finally:
        stop.set()
        thread.join(timeout=30)
        assert not thread.is_alive()


def _publishing(flags):
    """Publishes its results, then runs on (completeness) until told to finish."""
    def runner(on_results, **request):
        job_id = request["job_id"]
        (flags / f"{job_id}.started").touch()
        on_results(_result(cache_key=f"user_{job_id}"))
        _until(lambda: (flags / f"{job_id}.finish").exists(), timeout=60)
        return _result(cache_key=f"user_{job_id}")
    return runner


def _queue(*job_ids, uploads=None):
    for job_id in job_ids:
        request = {"job_id": job_id}
        if uploads:
            request["upload_fasta_path"] = str(uploads[job_id])
        cq.enqueue(job_id, request)
        time.sleep(0.01)  # queued_at orders the queue


def test_completeness_runs_on_while_the_next_comparison_starts(fast, tmp_path):
    runner = _publishing(tmp_path)
    _queue("a", "b", "c")
    with _working(runner):
        _until(lambda: (tmp_path / "b.started").exists())
        assert _state("a") == "running" and cq.read("a")["results"]["cache_key"] == "user_a"
        # a and b both finish their completeness; one is allowed beside a new comparison
        _until(lambda: (cq.read("b") or {}).get("results"))
        time.sleep(0.3)
        assert not (tmp_path / "c.started").exists() and cq.status("c")["ahead"] == 1
        (tmp_path / "a.finish").touch()
        _until(lambda: (tmp_path / "c.started").exists())
        assert _state("a") == "completed" and cq.read("a")["result"]["cache_key"] == "user_a"
        for job_id in ("b", "c"):
            (tmp_path / f"{job_id}.finish").touch()
        _until(lambda: _state("b") == _state("c") == "completed")


def test_without_a_background_allowance_the_worker_waits_for_completeness(fast, tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "comparison_background_completeness", 0)
    _queue("a", "b")
    with _working(_publishing(tmp_path)):
        _until(lambda: (cq.read("a") or {}).get("results"))
        time.sleep(0.3)
        assert not (tmp_path / "b.started").exists() and cq.status("b")["ahead"] == 1
        (tmp_path / "a.finish").touch()
        _until(lambda: (tmp_path / "b.started").exists())
        (tmp_path / "b.finish").touch()
        _until(lambda: _state("b") == "completed")


def test_two_large_uploads_never_run_side_by_side(fast, tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "comparison_large_upload_bytes", 10)
    uploads = {}
    for job_id, size in (("big1", 20), ("big2", 20), ("small", 5)):
        uploads[job_id] = tmp_path / f"{job_id}.fa"
        uploads[job_id].write_text("A" * size)
    _queue("big1", "big2", "small", uploads=uploads)
    with _working(_publishing(tmp_path)):
        _until(lambda: (cq.read("big1") or {}).get("results"))
        time.sleep(0.3)
        assert not (tmp_path / "big2.started").exists()
        assert cq.status("big2")["ahead"] == 1 and cq.status("small")["ahead"] == 2
        (tmp_path / "big1.finish").touch()
        _until(lambda: (cq.read("big2") or {}).get("results"))
        # a small upload starts beside a large one finishing its completeness
        _until(lambda: (tmp_path / "small.started").exists())
        for job_id in ("big2", "small"):
            (tmp_path / f"{job_id}.finish").touch()
        _until(lambda: _state("big2") == _state("small") == "completed")


def test_a_comparison_cancelled_while_queued_never_runs():
    _queue("a", "b")
    cancelled = cq.cancel("a")
    assert cancelled["state"] == "cancelled" and cancelled["finished_at"]
    assert cq.status("b")["ahead"] == 0
    assert cq.run_next(lambda **request: _result(cache_key=f"user_{request['job_id']}"))
    assert _state("a") == "cancelled" and cq.read("b")["result"]["cache_key"] == "user_b"
    assert not cq.run_next(lambda **_: pytest.fail("nothing else is queued"))
    assert cq.cancel("b")["state"] == "completed"  # a finished comparison stays as it is
    assert cq.cancel("c") == {"job_id": "c", "state": "unknown"}


def _running(pid):
    try:
        return Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()[0] != "Z"
    except OSError:
        return False


def test_cancelling_a_running_comparison_stops_it_and_every_tool_it_started(fast, tmp_path):
    def runner(on_results, **request):
        if request["job_id"] == "b":
            return _result(cache_key="user_b")
        tool = subprocess.Popen(["sleep", "300"])
        (tmp_path / "tool.pid").write_text(str(tool.pid))
        tool.wait()
        pytest.fail("the comparison went on after its tool was stopped")

    _queue("a", "b")
    with _working(runner):
        _until(lambda: (tmp_path / "tool.pid").exists())
        tool = int((tmp_path / "tool.pid").read_text())
        assert cq.cancel("a")["cancel_requested"] is True
        _until(lambda: _state("a") == "cancelled")
        _until(lambda: not _running(tool))
        _until(lambda: _state("b") == "completed")  # the slot is free again
    entry = cq.read("a")
    assert "process" not in entry and "error" not in entry and entry["finished_at"]


def test_a_comparison_cancelled_after_its_results_keeps_them(fast, tmp_path):
    abandoned = []
    _queue("a")
    with _working(_publishing(tmp_path), abandon=lambda request, reason: abandoned.append((request, reason))):
        _until(lambda: (cq.read("a") or {}).get("results"))
        cq.cancel("a")
        _until(lambda: _state("a") == "completed")
    assert cq.read("a")["result"]["cache_key"] == "user_a"
    assert abandoned == [({"job_id": "a"}, "The comparison was cancelled before completeness finished")]


def test_a_comparison_whose_process_dies_is_queued_again(fast, tmp_path):
    def runner(on_results, **request):
        if not (tmp_path / "died").exists():
            (tmp_path / "died").touch()
            os.kill(os.getpid(), signal.SIGKILL)  # the host running out of memory
        return _result()

    _queue("a")
    with _working(runner):
        _until(lambda: _state("a") == "completed")
    assert cq.read("a")["interruptions"] == 1


def test_a_deploy_waits_for_completeness_still_running(fast, tmp_path):
    for name in ("release_a", "release_b"):
        (tmp_path / name / "bioservice").mkdir(parents=True)
    link = tmp_path / "current"
    link.symlink_to(tmp_path / "release_a")

    def runner(on_results, **request):
        on_results(_result())
        link.unlink()
        link.symlink_to(tmp_path / "release_b")
        _until(lambda: (tmp_path / "finish").exists(), timeout=60)
        return _result()

    _queue("a", "b")
    with _working(runner, release_link=link / "bioservice") as worker:
        _until(lambda: (cq.read("a") or {}).get("results"))
        time.sleep(0.3)
        assert worker.is_alive() and _state("b") == "queued"
        (tmp_path / "finish").touch()
        worker.join(timeout=20)
        assert not worker.is_alive()
    assert _state("a") == "completed" and _state("b") == "queued"
