"""Regression tests for concurrent user submission processing.

Rails enqueues VCF and FASTA uploads onto Sidekiq immediately. These tests cover
the next boundary: the FastAPI application must dispatch two synchronous
pipeline handlers concurrently instead of serializing them on the event loop.
The real bioinformatics work is replaced by a barrier so the test fails unless
both requests enter their pipeline at the same time.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

from fastapi.testclient import TestClient

import main
from pipelines import file_annotation, vcf_processing
from schemas import PipelineResult


_SECRET_HEADER = {
    "X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails",
}


def _post_pair(path: str, payloads: list[dict]) -> list:
    with TestClient(main.app) as client:
        with ThreadPoolExecutor(max_workers=2) as executor:
            futures = [
                executor.submit(client.post, path, json=payload, headers=_SECRET_HEADER)
                for payload in payloads
            ]
            return [future.result(timeout=3) for future in futures]


def test_vcf_submissions_enter_pipeline_concurrently(monkeypatch):
    both_started = Barrier(2, timeout=1)

    def fake_run(req):
        both_started.wait()
        return PipelineResult(job_id=req.job_id, success=True)

    monkeypatch.setattr(vcf_processing, "run", fake_run)

    responses = _post_pair(
        "/process/vcf",
        [
            {"job_id": "vcf-user-1", "vcf_file_path": "/tmp/user-1.vcf"},
            {"job_id": "vcf-user-2", "vcf_file_path": "/tmp/user-2.vcf"},
        ],
    )

    assert [response.status_code for response in responses] == [200, 200]
    assert {response.json()["job_id"] for response in responses} == {
        "vcf-user-1", "vcf-user-2",
    }


def test_fasta_submissions_enter_preparation_concurrently(monkeypatch):
    both_started = Barrier(2, timeout=1)

    def fake_run(req):
        both_started.wait()
        return PipelineResult(job_id=req.job_id, success=True, accession="GCF_TEST.1")

    monkeypatch.setattr(file_annotation, "run", fake_run)

    responses = _post_pair(
        "/process/file-annotation",
        [
            {"job_id": "fasta-user-1", "genome_file_path": "/tmp/user-1.fa"},
            {"job_id": "fasta-user-2", "genome_file_path": "/tmp/user-2.fa"},
        ],
    )

    assert [response.status_code for response in responses] == [200, 200]
    assert {response.json()["job_id"] for response in responses} == {
        "fasta-user-1", "fasta-user-2",
    }
