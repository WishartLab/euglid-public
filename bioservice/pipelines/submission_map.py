"""Submission map backfill: the map of a FASTA result saved before comparisons
wrote one.

New comparisons write ``submission.cgview.json`` themselves, with a GC plot
measured while the upload is still on disk (pipelines/comparative.py). A result
completed earlier keeps its alignments, genes, report and tables but not its
upload, which is reclaimed once a comparison completes; this pass builds the
same map from those artifacts, without GC content, and says so in the map.
It never replaces a map the pipeline wrote, but fits one written before
fit_map existed that is too large to draw, in place, keeping its GC plot.
"""
from __future__ import annotations

import json
import logging
import re
from pathlib import Path

from config import settings
from schemas import SubmissionMapRequest, SubmissionMapResult
from services.submission_map import MAP_FILE, build_from_artifacts, fit_map, write_map

logger = logging.getLogger(__name__)

JOB_ID = re.compile(r"\A[A-Za-z0-9_]+\Z")


def _upload_dir(raw: str, job_id: str) -> Path:
    """The job's upload directory, resolved, or ValueError unless it lies under
    shared storage and is named after the job."""
    path = Path(raw).resolve()
    roots = [root.resolve() for root in (settings.uploads_dir, settings.data_dir)]
    if not any(path.is_relative_to(root) for root in roots):
        raise ValueError(f"{raw} is not under shared data storage")
    if not JOB_ID.match(job_id) or path.name != job_id:
        raise ValueError(f"{raw} is not the upload directory of {job_id}")
    return path


def run(req: SubmissionMapRequest) -> SubmissionMapResult:
    try:
        directory = _upload_dir(req.upload_dir, req.job_id)
        if not (directory / "comparison.metadata.json").is_file():
            return SubmissionMapResult(job_id=req.job_id, success=True, skipped="incomplete")
        existing = directory / MAP_FILE
        if existing.is_file():
            payload = json.loads(existing.read_text())
            pipeline = payload.get("built_from") == "pipeline"
            fittable = isinstance(payload.get("cgview"), dict) and isinstance(payload.get("layers"), dict)
            if pipeline or not req.force:
                layers = json.dumps(payload.get("layers"), sort_keys=True)
                if fittable:
                    fit_map(payload)
                if fittable and json.dumps(payload["layers"], sort_keys=True) != layers:
                    write_map(directory, payload)
                    logger.info("[%s] submission map fitted: %d features drawn", req.job_id,
                                len(payload["cgview"]["features"]))
                    return SubmissionMapResult(job_id=req.job_id, success=True, fitted=True,
                                               sequences=payload["sequences"]["count"],
                                               features=len(payload["cgview"]["features"]),
                                               gc_recorded=payload["layers"]["gc_content"]["recorded"])
                return SubmissionMapResult(job_id=req.job_id, success=True,
                                           skipped="built by the pipeline" if pipeline else "exists")
        payload = build_from_artifacts(directory, job_id=req.job_id)
        write_map(directory, payload)
        logger.info("[%s] submission map built from saved artifacts: %d sequences, %d features",
                    req.job_id, payload["sequences"]["count"], len(payload["cgview"]["features"]))
        return SubmissionMapResult(job_id=req.job_id, success=True, built=True,
                                   sequences=payload["sequences"]["count"],
                                   features=len(payload["cgview"]["features"]),
                                   gc_recorded=payload["layers"]["gc_content"]["recorded"])
    except Exception as exc:
        logger.exception("Submission map backfill failed for %s", req.job_id)
        return SubmissionMapResult(job_id=req.job_id, success=False, error=f"{type(exc).__name__}: {exc}")
