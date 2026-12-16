"""Job-local measurements. No process-wide CPU deltas attributed to a request."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from datetime import datetime, timezone
from importlib.metadata import PackageNotFoundError, version
import hashlib
import json
from pathlib import Path
import resource
import subprocess
import sys
import time

from services.ComparativeJson import atomic_write_json


def sha256_file(path, check_deadline=lambda: None):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        while block := stream.read(1024 * 1024):
            check_deadline()
            digest.update(block)
    return digest.hexdigest()


def sha256_files(paths, workers=8):
    """sha256_file for each path, in order. hashlib releases the GIL, so
    threads hash in parallel: 0.6 s for the 1,347 reference signatures (5 GB)
    on 16 threads, against 8 s on one."""
    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(sha256_file, paths))


def package_version(name):
    try:
        return version(name)
    except PackageNotFoundError:
        return None


class RunReceipt:
    def __init__(self, path, stages, *, job_id):
        self.path = Path(path)
        self.data = {
            "format": "assembly-run-receipt-v1", "job_id": job_id,
            "started_at": datetime.now(timezone.utc).isoformat(),
            "outcome": "running", "stages": [
                {"name": name, "outcome": "not_run", "wall_seconds": None,
                 "measurement": "unavailable"} for name in stages],
            "resource_notes": "CPU is the calling Python thread only; excludes tool CPU. "
                "RSS is a process lifetime high-water snapshot, shared by concurrent requests. "
                "Per-stage child CPU/peak RSS and physical I/O are unavailable.",
        }
        self.started = time.monotonic()
        self.save()

    @classmethod
    def reopen(cls, path):
        """A saved receipt, to record a stage that finishes after its run was
        published (completeness, resumed after the worker stopped)."""
        receipt = cls.__new__(cls)
        receipt.path = Path(path)
        receipt.data = json.loads(receipt.path.read_text())
        receipt.started = time.monotonic()
        return receipt

    def save(self):
        atomic_write_json(self.path, self.data)

    @contextmanager
    def stage(self, name, **parameters):
        item = next(s for s in self.data["stages"] if s["name"] == name)
        item.update(outcome="running", parameters=parameters,
                    started_at=datetime.now(timezone.utc).isoformat())
        wall, cpu = time.monotonic(), time.thread_time()
        self.save()
        try:
            yield item
            if item["outcome"] == "running":
                item["outcome"] = "completed"
        except BaseException as exc:
            item.update(outcome="timed_out" if isinstance(exc, (TimeoutError, subprocess.TimeoutExpired))
                        else "failed", error=str(exc)[:1000])
            raise
        finally:
            item.update(wall_seconds=time.monotonic() - wall, measurement="measured",
                        python_thread_cpu_seconds=time.thread_time() - cpu,
                        process_lifetime_peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                        * (1 if sys.platform == "darwin" else 1024),
                        child_cpu_seconds=None, stage_peak_rss_bytes=None, physical_io_bytes=None)
            self.save()

    def finish(self, outcome, **extra):
        self.data.update(outcome=outcome, wall_seconds=time.monotonic() - self.started,
                         finished_at=datetime.now(timezone.utc).isoformat(), **extra)
        for item in self.data["stages"]:
            if item["outcome"] == "not_run":
                item["reason"] = "Earlier stage failed or this phase was not applicable"
        self.save()


def read_optional(path):
    path = Path(path)
    return json.loads(path.read_text()) if path.is_file() else None
