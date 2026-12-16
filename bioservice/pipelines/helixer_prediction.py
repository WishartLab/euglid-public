"""One Helixer prediction, run by the Helixer queue's worker on the pipeline
host as a Hugging Face Job (tools/helixer.py).

It reads the upload where Rails stored it (this host's local copy when it has
one) and writes three files beside it:

    helixer.gff3      Helixer's GFF3, as Helixer wrote it
    helixer.log       what the Job printed
    helixer.run.json  the run's provenance (tools/helixer.py, helixer-run-v1),
                      written last: the prediction's completion marker

Reconciling the predictions with the transferred genes is a separate step
(pipelines/helixer_merge.py), once Rails has both results.
"""
from __future__ import annotations

import json
import logging
import re
import shutil
import uuid
from pathlib import Path

from config import settings
from services import upload_copies
from services.ComparativeJson import atomic_write_json
from tools import helixer

logger = logging.getLogger(__name__)

RAW_FILE = "helixer.gff3"
LOG_FILE = "helixer.log"
RUN_FILE = "helixer.run.json"
JOB_ID = re.compile(r"\A[A-Za-z0-9_]+\Z")


def upload_dir(raw: str, job_id: str) -> Path:
    """The job's upload directory, resolved, or ValueError unless it lies under
    shared storage and is named after the job."""
    path = Path(raw).resolve()
    roots = [root.resolve() for root in (settings.uploads_dir, settings.data_dir)]
    if not any(path.is_relative_to(root) for root in roots):
        raise ValueError(f"{raw} is not under shared data storage")
    if not JOB_ID.match(job_id or "") or path.name != job_id:
        raise ValueError(f"{raw} is not the upload directory of {job_id}")
    return path


def upload_fasta(raw: str, directory: Path) -> Path:
    path = Path(raw).resolve()
    if path.parent != directory:
        raise ValueError(f"{raw} is not inside the job's upload directory")
    return path


def run_prediction(*, job_id: str, upload_fasta_path: str, lineage: str, out_dir: str, species: str | None = None,
                   remote: dict | None = None, record=lambda remote: None, **_ignored) -> dict:
    """Run Helixer for one submission and write its files beside the upload.

    ``remote`` and ``record`` come from the queue: what an earlier worker
    recorded about this prediction's Hugging Face Job, and how to record it,
    so a restarted worker follows the same Job."""
    directory = upload_dir(out_dir, job_id)
    fasta = upload_fasta(upload_fasta_path, directory)
    # A re-run never leaves an earlier run's marker or output in place.
    for name in (RUN_FILE, RAW_FILE):
        (directory / name).unlink(missing_ok=True)
    for stale in directory.glob(".helixer-work-*"):
        shutil.rmtree(stale, ignore_errors=True)
    if not fasta.is_file():
        raise FileNotFoundError(f"The uploaded FASTA is missing: {fasta}")
    work = directory / f".helixer-work-{uuid.uuid4().hex[:8]}"
    work.mkdir(parents=True)
    try:
        provenance = helixer.run(fasta=upload_copies.local_copy(job_id, str(fasta)) or fasta, lineage=lineage,
                                 species=species or job_id, run_key=job_id, out_dir=work, log_path=work / LOG_FILE,
                                 remote=remote, record=record)
        provenance["input"]["fasta"] = str(fasta)
        (work / LOG_FILE).replace(directory / LOG_FILE)
        (work / RAW_FILE).replace(directory / RAW_FILE)
        provenance["output"]["file"] = RAW_FILE
        atomic_write_json(directory / RUN_FILE, provenance)
        logger.info("[%s] Helixer (%s) finished in %.0f s on %s", job_id, lineage, provenance["wall_seconds"] or 0,
                    provenance["hf"]["flavor"])
        return {"gff3": RAW_FILE, "run": RUN_FILE, "wall_seconds": provenance["wall_seconds"],
                "output_sha256": provenance["output"]["sha256"], "lineage": lineage}
    except BaseException:
        if (work / LOG_FILE).is_file():
            (work / LOG_FILE).replace(directory / LOG_FILE)
        raise
    finally:
        shutil.rmtree(work, ignore_errors=True)


def read_run(directory: Path) -> dict | None:
    path = Path(directory) / RUN_FILE
    if not path.is_file():
        return None
    return json.loads(path.read_text())
