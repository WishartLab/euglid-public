"""POST /process/helixer-merge: add a finished Helixer prediction to a
completed comparison's results (services/helixer_merge.py).

Rails calls it on the pipeline host once both have finished: the comparison
published its results and the GPU host wrote helixer.gff3 and
helixer.run.json beside the upload. It reads the upload (this host's copy when
matching made one) to check the predicted coding sequences, and writes
helixer.json, helixer.cgview.json and gene_models.gff3. Running it again gives
the same files.
"""
from __future__ import annotations

import fcntl
import logging
from contextlib import contextmanager

from pipelines.helixer_prediction import RAW_FILE, RUN_FILE, read_run, upload_dir, upload_fasta
from schemas import HelixerMergeRequest, HelixerMergeResult
from services import upload_copies
from services.helixer_merge import DATA_FILE, GENE_MODELS_FILE, MAP_LAYER_FILE, MalformedOutput, merge
from services.submission_map import helixer_layer

logger = logging.getLogger(__name__)

ARTIFACTS = (RAW_FILE, RUN_FILE, DATA_FILE, MAP_LAYER_FILE, GENE_MODELS_FILE)


@contextmanager
def _one_at_a_time(directory):
    """One merge per job at a time: a second request (a repeated check) waits,
    then writes the same files again, rather than racing the first."""
    with (directory / ".helixer-merge.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def run(req: HelixerMergeRequest) -> HelixerMergeResult:
    try:
        directory = upload_dir(req.upload_dir, req.job_id)
        original = upload_fasta(req.upload_fasta_path, directory)
        if not (directory / "comparison.metadata.json").is_file():
            raise FileNotFoundError("The comparison has not published its results")
        run_record = read_run(directory)
        if run_record is None:
            raise FileNotFoundError("helixer.run.json is missing: the GPU host did not finish this prediction")
        if not original.is_file():
            raise FileNotFoundError("The uploaded FASTA is no longer on disk, so the predicted coding sequences "
                                    "cannot be checked")
        fasta = upload_copies.local_copy(req.job_id, str(original)) or original
        with _one_at_a_time(directory):
            summary = merge(directory, job_id=req.job_id, upload_fasta=fasta, raw_gff3=directory / RAW_FILE,
                            run=run_record, map_layer=helixer_layer)
        logger.info("[%s] Helixer merged: %d predicted, %d added, %d set aside", req.job_id,
                    summary["predicted_genes"], summary["added"], summary["set_aside"])
        return HelixerMergeResult(job_id=req.job_id, success=True, summary=summary, run=run_record,
                                  artifacts=[name for name in ARTIFACTS if (directory / name).is_file()])
    except MalformedOutput as exc:
        logger.warning("[%s] Helixer output unreadable: %s", req.job_id, exc)
        return HelixerMergeResult(job_id=req.job_id, success=False, error_kind="malformed_output",
                                  error=f"Helixer's GFF3 could not be read: {exc}")
    except FileNotFoundError as exc:
        return HelixerMergeResult(job_id=req.job_id, success=False, error_kind="missing", error=str(exc))
    except Exception as exc:
        logger.exception("Helixer merge failed for %s", req.job_id)
        return HelixerMergeResult(job_id=req.job_id, success=False, error_kind="error",
                                  error=f"{type(exc).__name__}: {exc}")
