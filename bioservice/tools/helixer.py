"""Helixer on Hugging Face Jobs: what EUGLID runs, what it needs, and one run.

Each prediction is one Hugging Face Job on a GPU, in the published Helixer
0.3.7 image pinned by digest (``HELIXER_HF_IMAGE``), running the lab's
``helixer_parallel.py``: Helixer's own three steps, with the genome split into
chunks so post-processing runs on the Job's CPU cores while the GPU moves on
(docs/FASTA_PIPELINE.md, "Helixer gene prediction"). The lab's script and
Helixer's four lineage models live in a private bucket (``assets/``), and the
Job checks each against the checksums pinned here before it runs, so no other
script or model runs in their place.

A run sends the upload to the bucket (``runs/<run>/in/``), starts the Job,
follows it, and fetches Helixer's GFF3, the script's timings and what the Job
ran on from ``runs/<run>/out/``. The run folder is deleted once the files are
back, or once the run fails or is cancelled; ``sweep`` deletes any that was
left behind. GPU types are tried in
``HELIXER_HF_FLAVORS`` order: one that has not started after
``HELIXER_HF_WAIT_MINUTES`` is cancelled for the next, and the last keeps
waiting. Everything a worker needs to find the run again (the run folder, the
Job's id) is recorded through ``record`` as soon as it exists, so a worker that
restarts follows the same Job rather than paying for another.
"""
from __future__ import annotations

import hashlib
import importlib.util
import logging
import os
import shlex
import time
import uuid
from datetime import datetime, timedelta, timezone
from pathlib import Path

from config import settings

logger = logging.getLogger(__name__)

LINEAGES = ("fungi", "land_plant", "vertebrate", "invertebrate")
RUN_FORMAT = "helixer-run-v1"
BACKEND = "huggingface-jobs"
WRAPPER = "helixer_parallel.py"
# Helixer's default model for each lineage (resources/model_list.csv, the
# lowest priority), published in Zenodo record 10836346: file and SHA-256.
MODELS = {
    "fungi": ("fungi_v0.3_a_0100.h5", "8771f071769931519da8b504216fb16d1a97cc031034419bcf884a2f5d0a52cf"),
    "land_plant": ("land_plant_v0.3_a_0080.h5", "a15906dbd8d60ec8dd01eb1b905d4886c2554fbf04851adfd2242a5ceac41fdb"),
    "vertebrate": ("vertebrate_v0.3_m_0080.h5", "de29b6baade3630999b77fbe90e43e76bf8a18f21633c9781a32ec927061b370"),
    "invertebrate": ("invertebrate_v0.3_m_0100.h5",
                     "560fea6c2af5098e84ce5e67c1ccdeed5d20f914a76bd7dd4dd1a9b98bcbef91"),
}
MODEL_SOURCE = "https://zenodo.org/records/10836346/files/{name}?download=1"
# What a Job leaves in runs/<run>/out/.
OUTPUTS = ("helixer.gff3", "helixer.gff3.timings.tsv", "gpu.csv", "model.md5", "version.txt")
FINISHED = ("COMPLETED", "ERROR", "CANCELED", "DELETED")
POLL_SECONDS = 30.0
CLEAN_TRIES = 3
CLEAN_RETRY_SECONDS = 2.0
# How old a run folder the queue knows nothing about must be before the sweep
# deletes it: past any run's end (Rails stops one at HELIXER_MAX_RUN_HOURS, 48).
UNKNOWN_RUN_HOURS = 72
LABEL = "euglid-helixer"
# Exit status of a Job that found an asset other than the pinned one.
WRONG_ASSET = 3


class Unavailable(Exception):
    """Helixer cannot run here for that lineage; the message says why."""


def _api():
    # Uploads of a whole genome would otherwise draw progress bars in the log.
    os.environ.setdefault("HF_HUB_DISABLE_PROGRESS_BARS", "1")
    os.environ.setdefault("HF_HUB_DISABLE_TELEMETRY", "1")
    from huggingface_hub import HfApi
    return HfApi(token=settings.hf_token)


def _volume(**fields):
    from huggingface_hub import Volume
    return Volume(**fields)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _stage(info) -> str:
    stage = info.status.stage
    return str(getattr(stage, "value", stage)).upper()


def namespace() -> str | None:
    return (settings.helixer_hf_namespace or "").strip() or None


def bucket() -> str | None:
    if settings.helixer_hf_bucket:
        return settings.helixer_hf_bucket.strip()
    return f"{namespace()}/euglid-helixer" if namespace() else None


def flavors() -> list[str]:
    return [name.strip() for name in (settings.helixer_hf_flavors or "").split(",") if name.strip()]


def model(lineage: str) -> tuple[str, str]:
    """The lineage's model file and its SHA-256."""
    if lineage not in MODELS:
        raise Unavailable(f"Helixer has no {lineage} model")
    return MODELS[lineage]


def _installed() -> bool:
    return importlib.util.find_spec("huggingface_hub") is not None


def check(lineage: str) -> tuple[str, str]:
    """The lineage's model, or Unavailable with the reason Helixer cannot run.
    Asks Hugging Face nothing, so queueing stays quick; GET /helixer/health
    does."""
    found = model(lineage)
    if not _installed():
        raise Unavailable("huggingface_hub is not installed in this service's environment")
    if not settings.hf_token:
        raise Unavailable("No Hugging Face token is configured (HF_TOKEN is not set)")
    if not namespace():
        raise Unavailable("No Hugging Face account is configured for Helixer (HELIXER_HF_NAMESPACE is not set)")
    if not flavors():
        raise Unavailable("HELIXER_HF_FLAVORS names no GPU type")
    return found


def _hardware(api) -> dict:
    """Each Job hardware type by name: GPU, vCPUs and dollars per hour."""
    found = {}
    for item in api.list_jobs_hardware():
        accelerator = getattr(item, "accelerator", None)
        cpu = str(getattr(item, "cpu", "") or "")
        found[item.name] = {
            "gpu": f"{accelerator.model} {accelerator.vram}" if accelerator else None,
            "vcpu": int(cpu.split()[0]) if cpu.split() and cpu.split()[0].isdigit() else None,
            "usd_per_hour": round(float(item.unit_cost_usd) * 60, 4) if item.unit_label == "minute"
            else round(float(item.unit_cost_usd), 4),
        }
    return found


def installation() -> dict:
    """What Helixer would run with, for GET /helixer/health: the account,
    bucket, image, the lab's script, each GPU type with its price, and each
    lineage model in the bucket. ``problems`` lists what stops it running."""
    report = {
        "backend": BACKEND, "configured": False, "account": None, "namespace": namespace(), "bucket": bucket(),
        "image": settings.helixer_hf_image, "timeout": settings.helixer_hf_timeout,
        "wait_minutes": settings.helixer_hf_wait_minutes, "post_jobs": settings.helixer_hf_post_jobs,
        "gpu_slots": max(1, int(settings.helixer_gpu_slots or 1)),
        "wrapper": {"path": f"assets/{WRAPPER}", "sha256": settings.helixer_hf_wrapper_sha256, "present": False},
        "flavors": [], "models": {}, "problems": [],
    }
    for lineage in LINEAGES:
        name, sha256 = MODELS[lineage]
        report["models"][lineage] = {"path": f"assets/models/{name}", "sha256": sha256, "present": False,
                                     "available": False, "reason": None}
    try:
        check("fungi")
    except Unavailable as exc:
        report["problems"].append(str(exc))
        return _settle(report)
    api = _api()
    try:
        report["account"] = api.whoami().get("name")
    except Exception as exc:
        report["problems"].append(f"Hugging Face refused the token: {exc}")
        return _settle(report)
    try:
        hardware = _hardware(api)
    except Exception as exc:
        hardware = {}
        report["problems"].append(f"Hugging Face did not list its GPU types: {exc}")
    for name in flavors():
        known = hardware.get(name)
        report["flavors"].append({"name": name, "known": known is not None, **(known or {})})
        if hardware and known is None:
            report["problems"].append(f"Hugging Face has no GPU type {name!r} (HELIXER_HF_FLAVORS)")
    try:
        assets = {item.path: getattr(item, "size", None)
                  for item in api.list_bucket_tree(bucket(), prefix="assets", recursive=True)}
    except Exception as exc:
        report["problems"].append(f"The bucket {bucket()} could not be read: {exc}")
        return _settle(report)
    report["wrapper"]["present"] = f"assets/{WRAPPER}" in assets
    if not report["wrapper"]["present"]:
        report["problems"].append(f"The lab's {WRAPPER} is not in {bucket()} (assets/{WRAPPER})")
    for lineage, entry in report["models"].items():
        entry["present"] = entry["path"] in assets
        if not entry["present"]:
            entry["reason"] = f"The {lineage} model is not in {bucket()} ({entry['path']})"
    return _settle(report)


def _settle(report: dict) -> dict:
    for entry in report["models"].values():
        if entry["reason"] is None and not entry["present"]:
            entry["reason"] = report["problems"][0] if report["problems"] else "not checked"
        entry["available"] = entry["present"] and not report["problems"] and report["wrapper"]["present"]
    report["configured"] = not report["problems"] and report["wrapper"]["present"]
    return report


def job_script(*, input_name: str, lineage: str, species: str, post_jobs: int) -> str:
    """The Job's command: check the lab's script and the model against their
    pinned checksums, run the script with Helixer's steps called directly (the
    Job already runs in Helixer's image, so its ``apptainer exec`` calls go to
    a stand-in), and copy what it wrote to the run folder."""
    name, sha256 = model(lineage)
    q = shlex.quote
    wrapper, model_path = f"/assets/{WRAPPER}", f"/assets/models/{name}"
    return f"""set -eu
echo {q(settings.helixer_hf_wrapper_sha256 + "  " + wrapper)} | sha256sum -c --quiet || \
  {{ echo "The {WRAPPER} in the bucket is not the pinned one"; exit {WRONG_ASSET}; }}
echo {q(sha256 + "  " + model_path)} | sha256sum -c --quiet || \
  {{ echo "The {lineage} model in the bucket is not the pinned one"; exit {WRONG_ASSET}; }}
mkdir -p /tmp/shim /tmp/out /io/out
cat > /tmp/shim/apptainer <<'SHIM'
#!/bin/sh
# Stand-in for "apptainer exec [--nv] [--bind PATHS] IMAGE COMMAND...": run COMMAND here.
[ "$1" = exec ] && shift
while :; do case "$1" in --nv) shift ;; --bind) shift 2 ;; *) break ;; esac; done
shift
exec "$@"
SHIM
chmod +x /tmp/shim/apptainer
export PATH="/tmp/shim:$PATH" PYTHONNOUSERSITE=1
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv,noheader,nounits > /tmp/out/gpu.csv
md5sum {q(model_path)} | cut -c1-32 > /tmp/out/model.md5
(Helixer.py --version 2>&1 | grep -i helixer | tail -n 1) > /tmp/out/version.txt || true
echo "Helixer on $(cat /tmp/out/gpu.csv), {post_jobs} post-processing jobs"
python3 {q(wrapper)} --fasta {q("/io/in/" + input_name)} --lineage {q(lineage)} --species {q(species)} \
  --model {q(model_path)} --out /tmp/out/helixer.gff3 --workdir /tmp/work --post-jobs {int(post_jobs)}
cp /tmp/out/helixer.gff3 /tmp/out/helixer.gff3.timings.tsv /tmp/out/gpu.csv /tmp/out/model.md5 \
  /tmp/out/version.txt /io/out/
"""


def _input_name(fasta: Path) -> str:
    with Path(fasta).open("rb") as handle:
        gzipped = handle.read(2) == b"\x1f\x8b"
    return "genome.fna.gz" if gzipped else "genome.fna"


def _launch(api, remote: dict, flavor: str, *, lineage: str, species: str, hardware: dict) -> None:
    vcpu = (hardware.get(flavor) or {}).get("vcpu") or 8
    post_jobs = settings.helixer_hf_post_jobs or max(1, vcpu - 4)
    prefix = f"runs/{remote['run']}"
    job = api.run_job(
        image=settings.helixer_hf_image,
        command=["bash", "-c", job_script(input_name=remote["input"], lineage=lineage, species=species,
                                          post_jobs=post_jobs)],
        flavor=flavor, timeout=settings.helixer_hf_timeout, namespace=namespace(),
        name=f"{LABEL}-{remote['run']}", labels={"app": LABEL, "run": remote["run"]},
        volumes=[_volume(type="bucket", source=remote["bucket"], mount_path="/assets", path="assets",
                         read_only=True),
                 _volume(type="bucket", source=remote["bucket"], mount_path="/io", path=prefix, read_only=False)])
    remote.update(job_id=job.id, flavor=flavor, vcpu=vcpu, post_jobs=post_jobs, launched_at=_now(),
                  url=getattr(job, "url", None), step=f"Waiting for a GPU on Hugging Face ({flavor})")
    remote.setdefault("tried", []).append(flavor)
    logger.info("Helixer run %s: Hugging Face Job %s on %s", remote["run"], job.id, flavor)


def _adopt(api, remote: dict) -> None:
    """A Job started for this run before its id was recorded (the worker
    stopped in between): follow that one rather than start another."""
    try:
        jobs = list(api.list_jobs(labels={"app": LABEL, "run": remote["run"]}, namespace=namespace()))
    except Exception as exc:
        logger.warning("Helixer run %s: could not list its Jobs (%s)", remote["run"], exc)
        return
    live = [job for job in jobs if _stage(job) not in ("CANCELED", "DELETED")]
    if live:
        job = max(live, key=lambda job: str(job.created_at))
        remote.update(job_id=job.id, flavor=job.flavor, launched_at=_now(), url=getattr(job, "url", None),
                      step=f"Waiting for a GPU on Hugging Face ({job.flavor})")
        logger.info("Helixer run %s: following Job %s, started before it was recorded", remote["run"], job.id)


def _follow(api, remote: dict, record, *, lineage: str, species: str, hardware: dict):
    """Wait for the Job to end, moving to the next GPU type when one has not
    started in time; its last status."""
    wait = float(settings.helixer_hf_wait_minutes) * 60
    while True:
        info = api.inspect_job(job_id=remote["job_id"], namespace=namespace())
        stage = _stage(info)
        if stage in FINISHED:
            return info
        if stage == "RUNNING" and not remote.get("running_since"):
            gpu = (hardware.get(remote["flavor"]) or {}).get("gpu") or remote["flavor"]
            remote.update(running_since=_now(), step=f"Predicting genes on Hugging Face ({gpu})")
            record(dict(remote))
        elif stage == "SCHEDULING":
            names = flavors()
            position = names.index(remote["flavor"]) if remote["flavor"] in names else len(names) - 1
            waited = (datetime.now(timezone.utc) - datetime.fromisoformat(remote["launched_at"])).total_seconds()
            if position + 1 < len(names) and waited >= wait:
                api.cancel_job(job_id=remote["job_id"], namespace=namespace())
                remote.setdefault("abandoned", []).append(
                    {"job_id": remote["job_id"], "flavor": remote["flavor"], "waited_seconds": round(waited)})
                logger.info("Helixer run %s: no %s after %.0f min; trying %s", remote["run"], remote["flavor"],
                            waited / 60, names[position + 1])
                _launch(api, remote, names[position + 1], lineage=lineage, species=species, hardware=hardware)
                record(dict(remote))
        time.sleep(POLL_SECONDS)


def _logs(api, remote: dict) -> list[str]:
    try:
        return list(api.fetch_job_logs(job_id=remote["job_id"], namespace=namespace()))
    except Exception as exc:
        return [f"(the Job's log could not be fetched: {exc})"]


def _run_files(api, bucket_id: str, prefix: str) -> list:
    return [item for item in api.list_bucket_tree(bucket_id, prefix=prefix, recursive=True)
            if getattr(item, "type", "file") == "file"]


def _clean(api, remote: dict) -> None:
    """Delete the run's files from the bucket. Never raises: what still fails
    after CLEAN_TRIES is left to the queue worker's next sweep."""
    error = None
    for attempt in range(CLEAN_TRIES):
        time.sleep(CLEAN_RETRY_SECONDS * attempt)
        try:
            if paths := [item.path for item in _run_files(api, remote["bucket"], f"runs/{remote['run']}")]:
                api.batch_bucket_files(remote["bucket"], delete=paths)
            return
        except Exception as exc:
            error = exc
    logger.warning("Helixer run %s: its files are still in %s (%s); the next sweep deletes them", remote.get("run"),
                   remote.get("bucket"), error)


def sweep(in_use) -> int:
    """Delete the run folders no prediction needs any more, whatever kept them:
    a deletion that failed, a run interrupted for good, a Job that wrote after
    its files were deleted. The number deleted; never raises.

    ``in_use(run)`` is True for a run still going, False for one that has
    ended, and None for one the queue has no record of. That one may be another
    server's on the same bucket, so it goes only once UNKNOWN_RUN_HOURS old.
    A run is recorded before its folder exists, and the folders are listed
    before ``in_use`` is asked, so a run just starting is never taken for one
    that has ended."""
    if not (_installed() and settings.hf_token and bucket()):
        return 0
    api, runs, deleted = _api(), {}, 0
    try:
        for item in _run_files(api, bucket(), "runs"):
            runs.setdefault(item.path.split("/")[1], []).append(item)
    except Exception as exc:
        logger.warning("Helixer's run folders in %s could not be listed (%s)", bucket(), exc)
        return 0
    oldest = datetime.now(timezone.utc) - timedelta(hours=UNKNOWN_RUN_HOURS)
    for run, items in runs.items():
        used = in_use(run)
        dates = [getattr(item, "uploaded_at", None) for item in items]
        if used or (used is None and not all(date and date < oldest for date in dates)):
            continue
        try:
            api.batch_bucket_files(bucket(), delete=[item.path for item in items])
            deleted += 1
            logger.info("Helixer run %s has ended; deleted the files it had left in %s", run, bucket())
        except Exception as exc:
            logger.warning("Helixer run %s has ended but its files are still in %s (%s); trying again at the next "
                           "sweep", run, bucket(), exc)
    return deleted


def cancel(remote: dict | None) -> None:
    """Stop a run's Job and remove its files; for a cancelled prediction.
    Never raises: the Job's own time limit still bounds what it costs."""
    if not remote or not remote.get("run"):
        return
    api = _api()
    if remote.get("job_id"):
        try:
            api.cancel_job(job_id=remote["job_id"], namespace=namespace())
        except Exception as exc:
            logger.warning("Helixer run %s: Job %s could not be cancelled (%s)", remote["run"], remote["job_id"], exc)
    _clean(api, remote)


def _model_in_output(gff3: Path) -> str | None:
    """The model MD5 Helixer writes into its GFF3 header ("# <md5>  <path>")."""
    with gff3.open() as handle:
        for _ in range(50):
            line = handle.readline()
            if not line or not line.startswith("#"):
                return None
            words = line[1:].split()
            if words and len(words[0]) == 32 and all(c in "0123456789abcdef" for c in words[0].lower()):
                return words[0].lower()
    return None


def _verify(out_dir: Path, job_id: str, lineage: str) -> tuple[Path, str | None, str | None]:
    """The fetched GFF3, the model MD5 the Job computed and the one Helixer
    wrote into the GFF3, or an error when the GFF3 is missing, is not GFF3,
    or names another model."""
    gff3 = out_dir / "helixer.gff3"
    if not gff3.is_file() or gff3.stat().st_size == 0:
        raise FileNotFoundError(f"The Hugging Face Job {job_id} finished without leaving its GFF3")
    with gff3.open() as handle:
        if not handle.readline().startswith("##gff-version"):
            raise ValueError("Helixer's output does not start with a GFF3 header")
    reported_md5 = (out_dir / "model.md5").read_text().strip() if (out_dir / "model.md5").is_file() else None
    written_md5 = _model_in_output(gff3)
    if written_md5 and reported_md5 and written_md5 != reported_md5:
        raise ValueError(f"Helixer's output names model MD5 {written_md5}, not the {lineage} model the Job "
                         f"checked ({reported_md5})")
    return gff3, reported_md5, written_md5


def _timings(path: Path) -> dict | None:
    """The lab's script's timings: per chunk, and the run's GPU and wall time."""
    if not path.is_file():
        return None
    rows = [line.rstrip("\n").split("\t") for line in path.read_text().splitlines()[1:] if line.strip()]
    number = lambda value: float(value) if value not in ("", None) else None  # noqa: E731
    chunks = [{"chunk": r[0], "sequences": int(r[1]), "bp": int(r[2]), "convert_s": number(r[3]),
               "predict_s": number(r[4]), "post_s": number(r[5])} for r in rows if r[0] != "TOTAL_WALL"]
    total = next((r for r in rows if r[0] == "TOTAL_WALL"), None)
    return {"chunks": chunks, "gpu_seconds": number(total[4]) if total else None,
            "wall_seconds": number(total[5]) if total else None}


def _digest(path: Path) -> str:
    sha = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while block := handle.read(1 << 20):
            sha.update(block)
    return sha.hexdigest()


def run(*, fasta: Path, lineage: str, species: str, run_key: str, out_dir: Path, log_path: Path,
        remote: dict | None = None, record=lambda remote: None) -> dict:
    """Run Helixer on ``fasta`` as a Hugging Face Job; write ``helixer.gff3``
    into ``out_dir`` and the Job's log to ``log_path``; return the run's
    provenance (``helixer-run-v1``).

    ``remote`` is what an earlier worker recorded for this prediction: given,
    the run carries on with the same files and Job. Raises Unavailable when
    Helixer cannot run here, RuntimeError when the Job fails, and ValueError
    when what it wrote is not GFF3 or names another model.
    """
    name, model_sha256 = check(lineage)
    fasta, out_dir, log_path = Path(fasta), Path(out_dir), Path(log_path)
    api = _api()
    try:
        hardware = _hardware(api)
    except Exception as exc:  # only the post-processing count and the price depend on it
        logger.warning("Hugging Face did not list its GPU types (%s); assuming 8 vCPUs", exc)
        hardware = {}
    remote = dict(remote or {})
    if not remote.get("run"):
        remote = {"run": f"{run_key}-{uuid.uuid4().hex[:8]}", "bucket": bucket(), "input": _input_name(fasta),
                  "step": "Sending the genome to Hugging Face"}
        record(dict(remote))
    if not remote.get("job_id"):
        _adopt(api, remote)
    if not remote.get("job_id"):
        if not remote.get("uploaded"):
            api.batch_bucket_files(remote["bucket"], add=[(str(fasta), f"runs/{remote['run']}/in/{remote['input']}")])
            remote["uploaded"] = True
            record(dict(remote))
        _launch(api, remote, flavors()[0], lineage=lineage, species=species, hardware=hardware)
        record(dict(remote))
    info = _follow(api, remote, record, lineage=lineage, species=species, hardware=hardware)
    stage = _stage(info)
    lines = _logs(api, remote)
    log_path.write_text("\n".join([f"# Hugging Face Job {remote['job_id']} on {remote['flavor']} ({stage})",
                                   *(f"# {key}: {value}" for key, value in (("url", remote.get("url")),) if value),
                                   *lines]) + "\n")
    if stage != "COMPLETED":
        _clean(api, remote)
        tail = " | ".join(line.strip() for line in lines[-8:] if line.strip())[-1500:] or "no output"
        raise RuntimeError(f"The Hugging Face Job ended {stage.lower()} on {remote['flavor']}: {tail}")
    out_dir.mkdir(parents=True, exist_ok=True)
    try:
        api.download_bucket_files(remote["bucket"], [(f"runs/{remote['run']}/out/{file}", out_dir / file)
                                                     for file in OUTPUTS], raise_on_missing_files=False)
        gff3, reported_md5, written_md5 = _verify(out_dir, remote["job_id"], lineage)
    except Exception:
        _clean(api, remote)  # what it wrote is no use; a stop (SystemExit) keeps it for the next worker
        raise
    gpu = []
    if (out_dir / "gpu.csv").is_file():
        for line in (out_dir / "gpu.csv").read_text().splitlines():
            fields = [field.strip() for field in line.split(",")]
            if len(fields) >= 3:
                gpu.append({"name": fields[0], "memory_mib": int(fields[1]) if fields[1].isdigit() else fields[1],
                            "driver": fields[2]})
    version = (out_dir / "version.txt").read_text().strip() if (out_dir / "version.txt").is_file() else None
    durations = getattr(info, "durations", None)
    running = getattr(durations, "running_secs", None)
    price = (hardware.get(remote["flavor"]) or {}).get("usd_per_hour")
    provenance = {
        "format": RUN_FORMAT, "backend": BACKEND, "host": "Hugging Face Jobs",
        "build": {"version": version or None, "commit": None, "image": settings.helixer_hf_image,
                  "wrapper": WRAPPER, "wrapper_sha256": settings.helixer_hf_wrapper_sha256,
                  "command": ["python3", f"/assets/{WRAPPER}"]},
        "model": {"lineage": lineage, "path": f"assets/models/{name}", "sha256": model_sha256, "md5": reported_md5,
                  "source": MODEL_SOURCE.format(name=name), "confirmed_in_output": bool(written_md5)
                  and written_md5 == reported_md5},
        "gpu": gpu,
        "hf": {"job_id": remote["job_id"], "url": remote.get("url"), "namespace": namespace(),
               "flavor": remote["flavor"], "vcpu": remote.get("vcpu"), "abandoned": remote.get("abandoned", []),
               "scheduling_seconds": getattr(durations, "scheduling_secs", None), "running_seconds": running,
               "usd_per_hour": price,
               "cost_usd_estimate": round(running / 3600 * price, 4) if running and price else None},
        "parameters": {"lineage": lineage, "species": species, "post_jobs": remote.get("post_jobs"),
                       "extra_args": []},
        "timings": _timings(out_dir / "helixer.gff3.timings.tsv"),
        "started_at": info.started_at.isoformat(timespec="seconds") if getattr(info, "started_at", None) else None,
        "finished_at": info.finished_at.isoformat(timespec="seconds") if getattr(info, "finished_at", None)
        else _now(),
        "wall_seconds": float(running) if running is not None else None, "exit_status": 0,
        "input": {"fasta": str(fasta), "bytes": fasta.stat().st_size if fasta.is_file() else None},
        "output": {"bytes": gff3.stat().st_size, "sha256": _digest(gff3)},
    }
    _clean(api, remote)
    for extra in OUTPUTS[1:]:
        (out_dir / extra).unlink(missing_ok=True)
    return provenance
