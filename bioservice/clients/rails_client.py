"""HTTP client for talking to the Rails internal API.

Used by pipelines to:
- push progress updates (PATCH /api/internal/jobs/:id/progress)
- look up reference genome data (GET /api/internal/genomes/...)

All calls authenticate with a shared secret via the X-Bio-Service-Secret header.
"""
from __future__ import annotations

import logging
from typing import Any

import httpx

from config import settings

logger = logging.getLogger(__name__)


def _headers() -> dict[str, str]:
    return {
        "X-Bio-Service-Secret": settings.bio_service_secret,
        "Content-Type": "application/json",
        "Accept": "application/json",
    }


def update_progress(
    job_id: str,
    progress: int,
    current_step: str | None = None,
    reference_details: dict[str, Any] | None = None,
) -> None:
    """Push a progress update to Rails. Never raises — logs and continues on failure."""
    url = f"{settings.rails_base_url}/api/internal/jobs/{job_id}/progress"
    payload = {"progress": progress, "current_step": current_step}
    if reference_details is not None:
        payload["reference_details"] = reference_details
    try:
        with httpx.Client(timeout=10.0) as client:
            r = client.patch(url, json=payload, headers=_headers())
            if r.status_code >= 400:
                logger.warning("Rails progress update failed [%s]: %s", r.status_code, r.text[:200])
    except httpx.HTTPError as exc:
        logger.warning("Rails progress update error for %s: %s", job_id, exc)


def update_scan_progress(
    job_id: str, progress: int, current_step: str | None, stats: Any
) -> None:
    """Push a progress update carrying live FASTA scan counts.

    Separate from ``update_progress`` (which has five other callers that must
    not change shape) and deliberately given a shorter timeout: this fires
    roughly twice a second during a scan, so a stalled Rails should be given up
    on quickly rather than held onto. Never raises.
    """
    url = f"{settings.rails_base_url}/api/internal/jobs/{job_id}/progress"
    payload = {
        "progress": progress,
        "current_step": current_step,
        "scan_stats": stats.model_dump() if hasattr(stats, "model_dump") else stats,
    }
    try:
        with httpx.Client(timeout=5.0) as client:
            r = client.patch(url, json=payload, headers=_headers())
            if r.status_code >= 400:
                logger.warning("Rails scan progress failed [%s]: %s", r.status_code, r.text[:200])
    except httpx.HTTPError as exc:
        logger.warning("Rails scan progress error for %s: %s", job_id, exc)


def list_reference_genomes() -> list[dict[str, Any]]:
    """Read the complete, ID-ordered signature catalogue or raise.

    Never accept legacy unpaginated responses or return a partially read list.
    The upper ID bounds concurrent inserts; count/duplicate checks catch changes
    to catalogue membership during paging and require a fresh search.
    """
    url = f"{settings.rails_base_url}/api/internal/genomes/references"
    genomes: list[dict[str, Any]] = []
    seen: set[str] = set()
    params = {"after_id": 0, "per_page": 500}
    expected_total = None
    with httpx.Client(timeout=30.0) as client:
        while True:
            r = client.get(url, headers=_headers(), params=params)
            r.raise_for_status()
            page = r.json()
            if not isinstance(page, dict) or not {
                "genomes", "total", "through_id", "next_after_id"
            }.issubset(page):
                raise ValueError("Incomplete reference catalogue response")
            total, through_id = page["total"], page["through_id"]
            if (type(total) is not int or total < 0 or
                    type(through_id) is not int or through_id < params["after_id"]):
                raise ValueError("Invalid reference catalogue pagination")
            if expected_total is None:
                expected_total = total
                params["through_id"] = through_id
            if total != expected_total or through_id != params["through_id"]:
                raise ValueError("Reference catalogue changed during pagination")
            rows = page["genomes"]
            if not isinstance(rows, list) or len(rows) > params["per_page"]:
                raise ValueError("Invalid reference catalogue page")
            for row in rows:
                if not isinstance(row, dict):
                    raise ValueError("Invalid reference catalogue record")
                accession = row.get("accession_number")
                signature = row.get("sourmash_signature_path")
                if (not isinstance(accession, str) or not accession.strip() or
                        not isinstance(signature, str) or not signature.strip() or
                        accession in seen):
                    raise ValueError("Invalid or duplicate reference catalogue record")
                seen.add(accession)
                genomes.append(row)
            cursor = page["next_after_id"]
            if cursor is None:
                if len(genomes) != expected_total:
                    raise ValueError("Reference catalogue ended before all records were read")
                return genomes
            if (not rows or len(genomes) >= expected_total or
                    type(cursor) is not int or
                    not params["after_id"] < cursor <= through_id):
                raise ValueError("Reference catalogue cursor did not advance")
            params["after_id"] = cursor


def get_genome(accession: str) -> dict[str, Any] | None:
    """Fetch a single genome record from Rails by accession."""
    url = f"{settings.rails_base_url}/api/internal/genomes/{accession}"
    with httpx.Client(timeout=15.0) as client:
        r = client.get(url, headers=_headers())
        if r.status_code == 404:
            return None
        r.raise_for_status()
        return r.json()


def find_similar_by_actg(seq_len: int, a: int, c: int, t: int, g: int) -> list[str]:
    """Query Rails for reference genomes whose ACTG counts are within ±10% of the query."""
    url = f"{settings.rails_base_url}/api/internal/genomes/nearest_actg"
    payload = {
        "sequence_length": seq_len,
        "adenosine_count": a,
        "cytosine_count": c,
        "thymine_count": t,
        "guanine_count": g,
    }
    with httpx.Client(timeout=30.0) as client:
        r = client.post(url, json=payload, headers=_headers())
        r.raise_for_status()
        return r.json().get("accessions", [])
