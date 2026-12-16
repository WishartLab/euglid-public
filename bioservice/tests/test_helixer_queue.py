"""Helixer as Hugging Face Jobs: what it needs (tools/helixer.py), one run and
its provenance (pipelines/helixer_prediction.py), and the queue that starts
and follows the Jobs (services/helixer_queue.py), with its endpoints.

Hugging Face is a stand-in here (FakeHub): these tests start no Job and touch
no GPU. What ran on real GPUs is in docs/FASTA_PIPELINE.md ("Helixer gene
prediction", measured runs)."""
import gzip
import json
import os
import re
import subprocess
import threading
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path
from types import SimpleNamespace

import pytest
from fastapi import HTTPException

import main
from config import settings
from pipelines import helixer_prediction
from schemas import HelixerSubmissionRequest
from services import helixer_queue as hq
from tools import helixer

SECRET = settings.bio_service_secret
MODEL_MD5 = "c62d9615e722c2f927a0de3f4fcf5b70"
TIMINGS = "chunk\tsequences\tbp\tconvert_s\tpredict_s\tpost_s\nchunk000\t1\t9\t1\t50\t70\nTOTAL_WALL\t1\t9\t\t50\t118\n"


class FakeHub:
    """Hugging Face as tools/helixer.py uses it: a bucket of files, Jobs that
    move through the stages planned for them, and what was asked of it."""

    def __init__(self):
        self.files = {}          # bucket path -> bytes
        self.dates = {}          # bucket path -> when it was uploaded, where a test sets it
        self.failing_deletes = 0 # how many of the next deletions fail
        self.jobs = {}
        self.launched = []       # each run_job call's arguments
        self.uploads = []        # each bucket path added
        self.cancelled = []
        self.plans = []          # stage lists for the next Jobs, in order
        self.mode = "ok"
        self.logs = ["Helixer on NVIDIA A10G", "done: 1 genes"]
        self.token_ok = True

    # --- account and hardware
    def whoami(self):
        if not self.token_ok:
            raise RuntimeError("401 Unauthorized")
        return {"name": "lab"}

    def list_jobs_hardware(self):
        def hw(name, cpu, per_minute, gpu):
            return SimpleNamespace(name=name, cpu=cpu, unit_cost_usd=per_minute, unit_label="minute",
                                   accelerator=SimpleNamespace(model=gpu, vram="24 GB"))
        return [hw("a10g-large", "12 vCPU", 0.025, "A10G"), hw("l40sx1", "8 vCPU", 0.03, "L40S"),
                hw("cpu-basic", "2 vCPU", 0.000167, None)]

    # --- bucket
    def list_bucket_tree(self, bucket, prefix=None, recursive=None):
        return [SimpleNamespace(path=path, size=len(data), type="file",
                                uploaded_at=self.dates.get(path, datetime.now(timezone.utc)))
                for path, data in sorted(self.files.items()) if path.startswith(prefix or "")]

    def batch_bucket_files(self, bucket, add=None, delete=None, copy=None):
        for source, destination in add or []:
            self.files[destination] = Path(source).read_bytes()
            self.uploads.append(destination)
        if delete and self.failing_deletes:
            self.failing_deletes -= 1
            raise RuntimeError("503 Service Unavailable")
        for path in delete or []:
            self.files.pop(path, None)

    def download_bucket_files(self, bucket, files, raise_on_missing_files=False):
        for source, destination in files:
            if source in self.files:
                Path(destination).write_bytes(self.files[source])

    def create_bucket(self, bucket, private=None, exist_ok=False):
        return f"https://huggingface.co/buckets/{bucket}"

    # --- Jobs
    def run_job(self, *, image, command, flavor, timeout, namespace, name, labels, volumes):
        job_id = f"hfjob{len(self.jobs) + 1}"
        plan = self.plans.pop(0) if self.plans else ["SCHEDULING", "RUNNING", "COMPLETED"]
        self.jobs[job_id] = {"id": job_id, "flavor": flavor, "labels": labels, "plan": list(plan), "at": 0,
                             "created_at": datetime.now(timezone.utc)}
        self.launched.append({"image": image, "command": command, "flavor": flavor, "timeout": timeout,
                              "namespace": namespace, "labels": labels, "volumes": volumes})
        return self._info(job_id)

    def _info(self, job_id):
        job = self.jobs[job_id]
        stage = job["plan"][min(job["at"], len(job["plan"]) - 1)]
        return SimpleNamespace(id=job_id, flavor=job["flavor"], labels=job["labels"], created_at=job["created_at"],
                               status=SimpleNamespace(stage=stage), url=f"https://huggingface.co/jobs/lab/{job_id}",
                               durations=SimpleNamespace(scheduling_secs=5, running_secs=120, total_secs=125),
                               started_at=datetime(2026, 11, 26, 18, 0, tzinfo=timezone.utc),
                               finished_at=datetime(2026, 11, 26, 18, 2, tzinfo=timezone.utc))

    def inspect_job(self, *, job_id, namespace=None):
        job = self.jobs[job_id]
        info = self._info(job_id)
        job["at"] += 1
        if info.status.stage == "COMPLETED" and not job.get("wrote"):
            job["wrote"] = True
            self._write_outputs(job)
        return info

    def _write_outputs(self, job):
        out = f"runs/{job['labels']['run']}/out/"
        species = "job_abc"
        header = f"##gff-version 3.2.1\n##species {species}\n# {MODEL_MD5}  /assets/models/fungi_v0.3_a_0100.h5\n"
        gene = f"c1\tHelixer\tgene\t1\t9\t.\t+\t.\tID={species}_c1_000001\n"
        gff = {"ok": header + gene, "not_gff": "<html>\n", "other_model": header.replace(MODEL_MD5, "f" * 32) + gene}
        if self.mode != "no_gff":
            self.files[out + "helixer.gff3"] = gff[self.mode].encode()
        self.files[out + "helixer.gff3.timings.tsv"] = TIMINGS.encode()
        self.files[out + "gpu.csv"] = f"NVIDIA {'L40S' if job['flavor'] == 'l40sx1' else 'A10G'}, 23028, 620.70\n".encode()
        self.files[out + "model.md5"] = (MODEL_MD5 + "\n").encode()
        self.files[out + "version.txt"] = b"Helixer.py 0.3.7\n"

    def cancel_job(self, *, job_id, namespace=None):
        self.cancelled.append(job_id)
        if job_id in self.jobs:
            self.jobs[job_id].update(plan=["CANCELED"], at=0)

    def fetch_job_logs(self, *, job_id, namespace=None):
        return iter(self.logs)

    def list_jobs(self, *, labels=None, namespace=None):
        return [self._info(job_id) for job_id, job in self.jobs.items()
                if all(job["labels"].get(key) == value for key, value in (labels or {}).items())]


@pytest.fixture
def hub(tmp_path, monkeypatch):
    """A configured service as these tests see it: the stand-in Hub with the
    lab's script and the fungal model in the bucket, the queue in tmp."""
    fake = FakeHub()
    fake.files["assets/helixer_parallel.py"] = b"# the lab's script\n"
    fake.files["assets/models/fungi_v0.3_a_0100.h5"] = b"fungal weights"
    monkeypatch.setattr(helixer, "_api", lambda: fake)
    monkeypatch.setattr(helixer, "_volume", lambda **fields: fields)
    monkeypatch.setattr(helixer, "_installed", lambda: True)
    monkeypatch.setattr(helixer, "POLL_SECONDS", 0)
    monkeypatch.setattr(helixer, "CLEAN_RETRY_SECONDS", 0)
    for key, value in {"hf_token": "hf_test", "helixer_hf_namespace": "lab", "helixer_hf_bucket": None,
                       "helixer_hf_flavors": "a10g-large,l40sx1", "helixer_hf_wait_minutes": 15,
                       "helixer_hf_post_jobs": None, "helixer_queue_dir": tmp_path / "queue",
                       "helixer_gpu_slots": 1, "uploads_dir": tmp_path / "uploads"}.items():
        monkeypatch.setattr(settings, key, value)
    upload = tmp_path / "uploads" / "job_abc"
    upload.mkdir(parents=True)
    (upload / "genome.fasta").write_text(">c1\nACGTACGTA\n")
    fake.upload, fake.tmp = upload, tmp_path
    return fake


def _predict(hub, records=None, **overrides):
    arguments = {"job_id": "job_abc", "upload_fasta_path": str(hub.upload / "genome.fasta"), "lineage": "fungi",
                 "out_dir": str(hub.upload), **overrides}
    if records is not None:
        arguments["record"] = lambda remote: records.append(remote)
    return helixer_prediction.run_prediction(**arguments)


# --- what Helixer needs --------------------------------------------------------

def test_without_a_token_or_an_account_helixer_is_unavailable_and_says_why(hub, monkeypatch):
    assert helixer.check("fungi") == helixer.MODELS["fungi"]
    monkeypatch.setattr(settings, "hf_token", None)
    with pytest.raises(helixer.Unavailable, match="HF_TOKEN is not set"):
        helixer.check("fungi")
    monkeypatch.setattr(settings, "hf_token", "hf_test")
    monkeypatch.setattr(settings, "helixer_hf_namespace", "")
    with pytest.raises(helixer.Unavailable, match="HELIXER_HF_NAMESPACE is not set"):
        helixer.check("fungi")
    monkeypatch.setattr(helixer, "_installed", lambda: False)
    with pytest.raises(helixer.Unavailable, match="huggingface_hub is not installed"):
        helixer.check("fungi")


def test_a_lineage_helixer_has_no_model_for_is_unavailable(hub):
    with pytest.raises(helixer.Unavailable, match="no protist model"):
        helixer.check("protist")


def test_health_reports_the_account_gpu_types_and_the_models_in_the_bucket(hub):
    found = main.helixer_health(x_bio_service_secret=SECRET)
    assert found["configured"] and found["account"] == "lab" and found["bucket"] == "lab/euglid-helixer"
    assert found["image"].startswith("gglyptodon/helixer-docker@sha256:ed798e84")
    assert found["wrapper"]["present"] is True
    assert [(f["name"], f["usd_per_hour"], f["vcpu"]) for f in found["flavors"]] == [("a10g-large", 1.5, 12),
                                                                                    ("l40sx1", 1.8, 8)]
    assert found["models"]["fungi"]["available"] is True
    assert found["models"]["vertebrate"]["available"] is False
    assert "vertebrate model is not in lab/euglid-helixer" in found["models"]["vertebrate"]["reason"]
    assert found["problems"] == [] and found["queue"] == {"queued": 0, "running": 0}


def test_health_names_what_stops_helixer(hub, monkeypatch):
    hub.token_ok = False
    found = helixer.installation()
    assert not found["configured"] and "refused the token" in found["problems"][0]
    hub.token_ok = True
    del hub.files["assets/helixer_parallel.py"]
    monkeypatch.setattr(settings, "helixer_hf_flavors", "a10g-large,h9000")
    found = helixer.installation()
    assert not found["configured"]
    assert any("no GPU type 'h9000'" in problem for problem in found["problems"])
    assert any("helixer_parallel.py is not in" in problem for problem in found["problems"])


def test_the_job_script_checks_the_pinned_assets_and_runs_helixers_steps_directly(tmp_path):
    script = helixer.job_script(input_name="genome.fna.gz", lineage="land_plant", species="job_abc", post_jobs=8)
    assert f"{settings.helixer_hf_wrapper_sha256}  /assets/helixer_parallel.py' | sha256sum -c" in script
    assert f"{helixer.MODELS['land_plant'][1]}  /assets/models/land_plant_v0.3_a_0080.h5' | sha256sum -c" in script
    assert "exit 3" in script
    assert ("--fasta /io/in/genome.fna.gz --lineage land_plant --species job_abc" in script
            and "--post-jobs 8" in script)
    # The stand-in for apptainer runs the command it is handed, as the lab's script hands it.
    shim = tmp_path / "apptainer"
    shim.write_text(re.search(r"<<'SHIM'\n(.*?)SHIM\n", script, re.S).group(1))
    shim.chmod(0o755)
    ran = subprocess.run([str(shim), "exec", "--nv", "--bind", "/data,/tmp", "/images/helixer.sif", "echo", "a", "b"],
                         capture_output=True, text=True, check=True)
    assert ran.stdout == "a b\n"


# --- one run ---------------------------------------------------------------------

def test_a_run_sends_the_genome_starts_a_job_and_writes_helixers_gff3_and_its_provenance(hub):
    upload = hub.upload
    (upload / "helixer.run.json").write_text("{}")  # an earlier run's marker
    records = []
    result = _predict(hub, records)
    assert result["gff3"] == "helixer.gff3" and result["lineage"] == "fungi"

    launch = hub.launched[0]
    run_key = launch["labels"]["run"]
    assert run_key.startswith("job_abc-") and launch["labels"]["app"] == "euglid-helixer"
    assert launch["flavor"] == "a10g-large" and launch["timeout"] == "12h" and launch["namespace"] == "lab"
    assert launch["image"] == settings.helixer_hf_image
    assert launch["volumes"] == [
        {"type": "bucket", "source": "lab/euglid-helixer", "mount_path": "/assets", "path": "assets",
         "read_only": True},
        {"type": "bucket", "source": "lab/euglid-helixer", "mount_path": "/io", "path": f"runs/{run_key}",
         "read_only": False}]
    script = launch["command"][2]
    assert "--lineage fungi --species job_abc" in script and "--post-jobs 8" in script  # 12 vCPUs - 4
    assert hub.uploads == [f"runs/{run_key}/in/genome.fna"]

    run = json.loads((upload / "helixer.run.json").read_text())
    assert run["format"] == "helixer-run-v1" and run["backend"] == "huggingface-jobs"
    assert run["build"]["version"] == "Helixer.py 0.3.7" and run["build"]["commit"] is None
    assert run["build"]["wrapper_sha256"] == settings.helixer_hf_wrapper_sha256
    assert run["model"] == {"lineage": "fungi", "path": "assets/models/fungi_v0.3_a_0100.h5",
                            "sha256": helixer.MODELS["fungi"][1], "md5": MODEL_MD5,
                            "source": helixer.MODEL_SOURCE.format(name="fungi_v0.3_a_0100.h5"),
                            "confirmed_in_output": True}
    assert run["gpu"] == [{"name": "NVIDIA A10G", "memory_mib": 23028, "driver": "620.70"}]
    assert run["hf"]["job_id"] == "hfjob1" and run["hf"]["flavor"] == "a10g-large"
    assert run["hf"]["running_seconds"] == 120 and run["hf"]["cost_usd_estimate"] == 0.05
    assert run["timings"]["gpu_seconds"] == 50 and run["timings"]["chunks"][0]["post_s"] == 70
    assert run["wall_seconds"] == 120 and run["input"]["fasta"] == str(upload / "genome.fasta")
    assert "job_abc_c1_000001" in (upload / "helixer.gff3").read_text()
    assert "done: 1 genes" in (upload / "helixer.log").read_text()
    assert not [path for path in hub.files if path.startswith("runs/")]  # the run's files are gone
    assert not list(upload.glob(".helixer-work-*"))

    assert records[0]["step"] == "Sending the genome to Hugging Face" and "job_id" not in records[0]
    assert any(r.get("job_id") == "hfjob1" and r["step"] == "Waiting for a GPU on Hugging Face (a10g-large)"
               for r in records)
    assert records[-1]["step"] == "Predicting genes on Hugging Face (A10G 24 GB)"


def test_a_gzipped_upload_keeps_its_compression_on_the_way(hub):
    with gzip.open(hub.upload / "genome.fasta", "wt") as handle:
        handle.write(">c1\nACGTACGTA\n")
    _predict(hub)
    assert hub.launched[0]["labels"]["run"] in hub.uploads[0] and hub.uploads[0].endswith("/in/genome.fna.gz")
    assert "--fasta /io/in/genome.fna.gz" in hub.launched[0]["command"][2]


def test_a_restarted_worker_follows_the_recorded_job_instead_of_starting_another(hub):
    hub.files["runs/job_abc-1234abcd/in/genome.fna"] = b">c1\nACGTACGTA\n"
    job = hub.run_job(image="x", command=[], flavor="a10g-large", timeout="12h", namespace="lab", name="n",
                      labels={"app": "euglid-helixer", "run": "job_abc-1234abcd"}, volumes=[])
    remote = {"run": "job_abc-1234abcd", "bucket": "lab/euglid-helixer", "input": "genome.fna", "uploaded": True,
              "job_id": job.id, "flavor": "a10g-large", "launched_at": datetime.now(timezone.utc).isoformat()}
    _predict(hub, remote=remote)
    assert len(hub.launched) == 1 and hub.uploads == []
    assert json.loads((hub.upload / "helixer.run.json").read_text())["hf"]["job_id"] == job.id


def test_a_job_started_before_its_id_was_recorded_is_found_by_its_label(hub):
    hub.files["runs/job_abc-1234abcd/in/genome.fna"] = b">c1\nACGTACGTA\n"
    job = hub.run_job(image="x", command=[], flavor="a10g-large", timeout="12h", namespace="lab", name="n",
                      labels={"app": "euglid-helixer", "run": "job_abc-1234abcd"}, volumes=[])
    _predict(hub, remote={"run": "job_abc-1234abcd", "bucket": "lab/euglid-helixer", "input": "genome.fna",
                          "uploaded": True})
    assert len(hub.launched) == 1 and hub.uploads == []
    assert json.loads((hub.upload / "helixer.run.json").read_text())["hf"]["job_id"] == job.id


def test_a_gpu_type_that_does_not_start_in_time_is_given_up_for_the_next(hub, monkeypatch):
    monkeypatch.setattr(settings, "helixer_hf_wait_minutes", 0)
    hub.plans = [["SCHEDULING"], ["SCHEDULING", "SCHEDULING", "RUNNING", "COMPLETED"]]
    _predict(hub)
    assert [launch["flavor"] for launch in hub.launched] == ["a10g-large", "l40sx1"]
    assert hub.cancelled == ["hfjob1"]  # the last type keeps waiting: nothing more is cancelled
    assert "--post-jobs 4" in hub.launched[1]["command"][2]  # 8 vCPUs - 4
    run = json.loads((hub.upload / "helixer.run.json").read_text())
    assert run["hf"]["flavor"] == "l40sx1" and run["gpu"][0]["name"] == "NVIDIA L40S"
    assert run["hf"]["abandoned"][0]["flavor"] == "a10g-large" and run["hf"]["abandoned"][0]["job_id"] == "hfjob1"


def test_a_failed_job_fails_the_run_keeps_its_log_and_removes_its_files(hub):
    hub.plans = [["RUNNING", "ERROR"]]
    hub.logs = ["chunk000 converted", "CUDA out of memory"]
    with pytest.raises(RuntimeError, match="ended error on a10g-large: .*CUDA out of memory"):
        _predict(hub)
    upload = hub.upload
    assert not (upload / "helixer.run.json").exists() and not (upload / "helixer.gff3").exists()
    assert "CUDA out of memory" in (upload / "helixer.log").read_text()
    assert not [path for path in hub.files if path.startswith("runs/")]


@pytest.mark.parametrize("mode, error, message", [
    ("not_gff", ValueError, "does not start with a GFF3 header"),
    ("other_model", ValueError, "names model MD5 f{32}, not the fungi model"),
    ("no_gff", FileNotFoundError, "without leaving its GFF3"),
])
def test_a_job_that_wrote_the_wrong_thing_fails_the_run(hub, mode, error, message):
    hub.mode = mode
    with pytest.raises(error, match=message):
        _predict(hub)
    assert not (hub.upload / "helixer.run.json").exists() and not (hub.upload / "helixer.gff3").exists()
    assert not [path for path in hub.files if path.startswith("runs/")]


def test_cancelling_a_run_stops_its_job_and_removes_its_files(hub):
    hub.files["runs/job_abc-1234abcd/in/genome.fna"] = b">c1\n"
    helixer.cancel({"run": "job_abc-1234abcd", "bucket": "lab/euglid-helixer", "job_id": "hfjob9"})
    assert hub.cancelled == ["hfjob9"] and not hub.files.get("runs/job_abc-1234abcd/in/genome.fna")
    helixer.cancel(None)  # nothing recorded: nothing to do


def test_a_run_refuses_paths_outside_the_jobs_upload_directory(hub, tmp_path):
    with pytest.raises(ValueError, match="not the upload directory"):
        _predict(hub, job_id="job_other")
    with pytest.raises(ValueError, match="not inside the job's upload directory"):
        _predict(hub, upload_fasta_path=str(tmp_path / "x.fasta"))


# --- the queue -----------------------------------------------------------------

def test_queueing_again_changes_nothing_until_a_later_attempt_after_a_failure(hub):
    first = hq.enqueue("job_abc", {"job_id": "job_abc"}, attempt=1)
    assert hq.enqueue("job_abc", {"job_id": "job_abc", "other": 1}, attempt=1) == first
    assert hq.enqueue("job_abc", {"job_id": "job_abc"}, attempt=2) == first

    def broken(**request):
        raise RuntimeError("The Hugging Face Job ended error")
    assert hq.run_next(broken)
    failed = hq.status("job_abc")
    assert failed["state"] == "failed" and failed["error"]["detail"] == "The Hugging Face Job ended error"
    assert hq.enqueue("job_abc", {"job_id": "job_abc"}, attempt=2)["state"] == "queued"


def test_predictions_wait_for_a_free_slot(hub, monkeypatch):
    for job in ("job_a", "job_b", "job_c"):
        hq.enqueue(job, {"job_id": job})
    assert hq._claim()["job_id"] == "job_a"
    assert hq._claim() is None  # one slot, taken
    assert hq.status("job_b")["ahead"] == 1 and hq.status("job_c")["ahead"] == 2
    monkeypatch.setattr(settings, "helixer_gpu_slots", 2)
    assert hq.status("job_b")["ahead"] == 0
    assert hq._claim()["job_id"] == "job_b"
    assert hq._claim() is None


def test_a_running_prediction_reports_its_step_on_hugging_face(hub):
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    hq._claim()
    hq._update("job_abc", remote={"run": "r", "job_id": "hfjob1", "step": "Waiting for a GPU on Hugging Face (x)"})
    assert hq.status("job_abc")["step"] == "Waiting for a GPU on Hugging Face (x)"


def test_cancelling_a_queued_prediction_means_it_never_runs(hub):
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    assert hq.cancel("job_abc")["state"] == "cancelled"
    assert hq.run_next(lambda **request: pytest.fail("ran")) is False
    assert hq.cancel("job_none")["state"] == "unknown"


def test_the_worker_stops_a_prediction_cancelled_while_it_runs_and_its_job(hub, monkeypatch):
    monkeypatch.setattr(hq, "POLL_SECONDS", 0.05)
    started = hub.tmp / "started"

    def following(**request):
        request["record"]({"run": "job_abc-1", "bucket": "lab/euglid-helixer", "job_id": "hfjob7"})
        started.write_text("yes")
        time.sleep(60)
        return {}
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    stop = threading.Event()
    worker = threading.Thread(target=hq.work, args=(stop, following), daemon=True)
    worker.start()
    try:
        deadline = time.monotonic() + 20
        while not started.exists() and time.monotonic() < deadline:
            time.sleep(0.05)
        assert hq.status("job_abc")["state"] == "running"
        assert hq.cancel("job_abc")["cancel_requested"] is True
        while hq.status("job_abc")["state"] == "running" and time.monotonic() < deadline:
            time.sleep(0.05)
        assert hq.status("job_abc")["state"] == "cancelled"
        assert hub.cancelled == ["hfjob7"]
    finally:
        stop.set()
        worker.join(10)


def test_cancelling_a_prediction_waiting_to_be_followed_again_cancels_its_job(hub):
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    hq._claim()
    hq._update("job_abc", remote={"run": "job_abc-1", "bucket": "lab/euglid-helixer", "job_id": "hfjob3"},
               process={"host": "elsewhere", "pid": 1, "started": "0"})
    hq.recover()
    assert hq.status("job_abc")["state"] == "queued"
    assert hq.cancel("job_abc")["state"] == "cancelled" and hub.cancelled == ["hfjob3"]


def test_an_interrupted_prediction_without_a_job_runs_again_then_fails(hub):
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    for expected in ("queued", "queued", "failed"):
        entry = hq._claim()
        hq._update("job_abc", process={"host": "elsewhere", "pid": 1, "started": "0"})
        hq.recover()
        assert hq.status("job_abc")["state"] == expected
    assert "interrupted 3 times" in hq.status("job_abc")["error"]["detail"]
    assert entry["attempt"] == 1


def test_a_stopped_worker_leaves_a_recorded_job_to_be_followed_again_without_counting_it(hub):
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    remote = {"run": "job_abc-1", "bucket": "lab/euglid-helixer", "job_id": "hfjob1"}
    for _ in range(5):  # more stops than an interruption would be allowed
        hq._claim()
        hq._update("job_abc", remote=remote, process={"host": "elsewhere", "pid": 1, "started": "0"})
        hq.recover()
        state = hq.status("job_abc")
        assert state["state"] == "queued" and state["interruptions"] == 0
    assert state["detached"] == 5 and hub.cancelled == []
    seen = {}

    def runner(**request):
        seen.update(request)
        return {}
    assert hq.run_next(runner)
    assert seen["remote"] == remote and callable(seen["record"])
    assert hq.status("job_abc")["state"] == "completed"


def test_a_deploy_leaves_running_jobs_to_the_next_worker(hub, monkeypatch, tmp_path):
    monkeypatch.setattr(hq, "POLL_SECONDS", 0.05)
    (tmp_path / "release_a").mkdir()
    (tmp_path / "release_b").mkdir()
    link = tmp_path / "current"
    link.symlink_to(tmp_path / "release_a")

    def following(**request):
        request["record"]({"run": "job_abc-1", "bucket": "lab/euglid-helixer", "job_id": "hfjob5"})
        time.sleep(60)
        return {}
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    worker = threading.Thread(target=hq.work, args=(threading.Event(), following), kwargs={"release_link": link},
                              daemon=True)
    worker.start()
    deadline = time.monotonic() + 20
    while not (hq.read("job_abc") or {}).get("remote") and time.monotonic() < deadline:
        time.sleep(0.05)
    link.unlink()
    link.symlink_to(tmp_path / "release_b")
    worker.join(15)
    assert not worker.is_alive()  # it did not wait for the 60-second "Job"
    entry = hq.read("job_abc")
    assert entry["state"] == "queued" and entry["remote"]["job_id"] == "hfjob5"
    assert entry["detached"] == 1 and entry["interruptions"] == 0 and hub.cancelled == []


# --- nothing of a submission stays on Hugging Face ----------------------------

def _runs(hub):
    return sorted({path.split("/")[1] for path in hub.files if path.startswith("runs/")})


def test_a_deletion_that_fails_is_tried_again_at_once(hub):
    hub.failing_deletes = helixer.CLEAN_TRIES - 1
    _predict(hub)
    assert _runs(hub) == []


def test_a_genome_whose_deletion_kept_failing_is_deleted_by_the_next_sweep(hub):
    hub.failing_deletes = helixer.CLEAN_TRIES
    hq.enqueue("job_abc", {"job_id": "job_abc", "upload_fasta_path": str(hub.upload / "genome.fasta"),
                           "lineage": "fungi", "out_dir": str(hub.upload)})
    assert hq.run_next(helixer_prediction.run_prediction)
    # The prediction itself is unaffected; its genome is still there.
    assert hq.status("job_abc")["state"] == "completed"
    [run] = _runs(hub)
    assert f"runs/{run}/in/genome.fna" in hub.files

    hub.failing_deletes = 1  # and the first sweep may fail too
    hq._sweep()
    assert _runs(hub) == [run]
    hq._sweep()
    assert _runs(hub) == []
    assert "assets/helixer_parallel.py" in hub.files  # only runs/ is swept


def test_the_sweep_leaves_a_run_still_going_and_takes_what_has_ended(hub):
    def running(job_id, run):
        hq.enqueue(job_id, {"job_id": job_id})
        hq._update(job_id, state="running", remote={"run": run, "bucket": "lab/euglid-helixer"})
        hub.files[f"runs/{run}/in/genome.fna"] = b">c1\n"
    running("job_going", "job_going-1234abcd")
    # An earlier attempt's folder, beside the one the second attempt uses now.
    running("job_again", "job_again-2222bbbb")
    hub.files["runs/job_again-1111aaaa/in/genome.fna"] = b">c1\n"
    running("job_waiting", "job_waiting-1234abcd")
    hq._update("job_waiting", state="queued")  # to be followed again after a restart
    for state in hq.FINISHED:
        running(f"job_{state}", f"job_{state}-1234abcd")
        hq._update(f"job_{state}", state=state)

    hq._sweep()
    assert _runs(hub) == ["job_again-2222bbbb", "job_going-1234abcd", "job_waiting-1234abcd"]


def test_an_interrupted_prediction_that_is_given_up_leaves_no_genome_behind(hub):
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    hub.files["runs/job_abc-1234abcd/in/genome.fna"] = b">c1\n"
    for _ in range(hq.MAX_INTERRUPTIONS + 1):
        hq._claim()
        hq._update("job_abc", remote={"run": "job_abc-1234abcd", "bucket": "lab/euglid-helixer"},
                   process={"host": "elsewhere", "pid": 1, "started": "0"})
        hq.recover()
    assert hq.status("job_abc")["state"] == "failed"
    hq._sweep()
    assert _runs(hub) == []


def test_a_run_the_queue_has_no_record_of_goes_only_once_it_is_old(hub):
    now = datetime.now(timezone.utc)
    for run, hours in {"job_elsewhere-1234abcd": 47, "job_lost-1234abcd": helixer.UNKNOWN_RUN_HOURS + 1}.items():
        hub.files[f"runs/{run}/in/genome.fna"] = b">c1\n"
        hub.dates[f"runs/{run}/in/genome.fna"] = now - timedelta(hours=hours)
    hub.files["runs/job_undated-1234abcd/in/genome.fna"] = b">c1\n"
    hub.dates["runs/job_undated-1234abcd/in/genome.fna"] = None
    hq._sweep()
    assert _runs(hub) == ["job_elsewhere-1234abcd", "job_undated-1234abcd"]


def test_the_sweep_asks_nothing_without_an_account_and_survives_an_outage(hub, monkeypatch):
    monkeypatch.setattr(hub, "list_bucket_tree", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("offline")))
    hq._sweep()
    monkeypatch.setattr(helixer, "_api", lambda: pytest.fail("asked Hugging Face"))
    monkeypatch.setattr(settings, "hf_token", None)
    hq._sweep()


def test_the_worker_sweeps_as_it_starts_and_then_at_intervals(hub, monkeypatch):
    monkeypatch.setattr(hq, "POLL_SECONDS", 0.01)
    monkeypatch.setattr(hq, "SWEEP_SECONDS", 0.05)
    hq.enqueue("job_abc", {"job_id": "job_abc"})
    hq._update("job_abc", state="completed")
    stop = threading.Event()
    worker = threading.Thread(target=hq.work, args=(stop, lambda **_: {}), daemon=True)
    worker.start()
    try:
        for _ in range(2):  # at the start, and again for what appears later
            hub.files["runs/job_abc-1234abcd/out/helixer.gff3"] = b"late"
            deadline = time.monotonic() + 10
            while _runs(hub) and time.monotonic() < deadline:
                time.sleep(0.01)
            assert _runs(hub) == []
    finally:
        stop.set()
        worker.join(10)


# --- endpoints ---------------------------------------------------------------

def _request(hub, **overrides):
    return HelixerSubmissionRequest(**{"job_id": "job_abc", "upload_fasta_path": str(hub.upload / "genome.fasta"),
                                       "out_dir": str(hub.upload), "lineage": "fungi", **overrides})


def test_the_endpoint_queues_a_prediction(hub):
    answer = main.queue_helixer_prediction(_request(hub, attempt=2), x_bio_service_secret=SECRET)
    assert (answer["state"], answer["attempt"], answer["ahead"]) == ("queued", 2, 0)
    entry = hq.read("job_abc")
    assert entry["request"] == {"job_id": "job_abc", "upload_fasta_path": str(hub.upload / "genome.fasta"),
                                "lineage": "fungi", "out_dir": str(hub.upload.resolve()), "species": "job_abc"}
    assert main.helixer_prediction_status("job_abc", x_bio_service_secret=SECRET)["state"] == "queued"
    assert main.cancel_helixer_prediction("job_abc", x_bio_service_secret=SECRET)["state"] == "cancelled"


def test_the_endpoint_answers_unavailable_and_queues_nothing_without_a_token(hub, monkeypatch):
    monkeypatch.setattr(settings, "hf_token", None)
    answer = main.queue_helixer_prediction(_request(hub), x_bio_service_secret=SECRET)
    assert answer["state"] == "unavailable" and "HF_TOKEN" in answer["reason"]
    assert hq.read("job_abc") is None


def test_the_endpoint_refuses_paths_outside_shared_storage_and_a_wrong_secret(hub, tmp_path):
    with pytest.raises(HTTPException) as refused:
        main.queue_helixer_prediction(_request(hub, out_dir=str(tmp_path)), x_bio_service_secret=SECRET)
    assert refused.value.status_code == 400
    with pytest.raises(HTTPException) as unauthorised:
        main.helixer_prediction_status("job_abc", x_bio_service_secret="wrong")
    assert unauthorised.value.status_code == 401
    with pytest.raises(HTTPException) as bad_id:
        main.helixer_prediction_status("../etc", x_bio_service_secret=SECRET)
    assert bad_id.value.status_code == 400
