"""How `datasets` failures are classified, and what the operator is told.

This exists because of a real failure. `genomes:gene_structures` on the dev
server died after 59 seconds with:

    datasets download gff3 failed after 4 attempts. Last stderr:
    Error: [gateway] 400 Bad Request

which reads as an NCBI outage. It was an invalid NCBI_API_KEY: verified against
the live API that both a malformed key and a well-formed but unregistered one
produce exactly that string, exit code 1. The retry loop then backed off four
times over a condition that could never clear, and the message named neither the
cause nor the fix.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import NCBIDatasets  # noqa: E402


def _result(returncode, stderr):
    return subprocess.CompletedProcess(args=[], returncode=returncode, stdout="", stderr=stderr)


@pytest.fixture
def runs(monkeypatch):
    """Record every subprocess invocation and hand back canned results."""
    calls = []

    def fake_run(cmd, **_kwargs):
        calls.append(list(cmd))
        return fake_run.results[min(len(calls) - 1, len(fake_run.results) - 1)]

    fake_run.results = [ _result(0, "") ]
    monkeypatch.setattr(NCBIDatasets.subprocess, "run", fake_run)
    monkeypatch.setattr(NCBIDatasets.time, "sleep", lambda _s: None)
    return calls, fake_run


GATEWAY_400 = "Error: [gateway] 400 Bad Request"


def test_a_rejected_request_is_not_retried(runs):
    calls, fake_run = runs
    fake_run.results = [ _result(1, GATEWAY_400) ]

    with pytest.raises(Exception):
        NCBIDatasets._run_with_retries(["datasets", "download"], label="download")

    # One attempt, not four: waiting cannot make a 400 into a 200.
    assert len(calls) == 1


def test_a_rejected_request_names_the_api_key_when_one_was_sent(runs):
    _calls, fake_run = runs
    fake_run.results = [ _result(1, GATEWAY_400) ]

    with pytest.raises(Exception) as excinfo:
        NCBIDatasets._run_with_retries(
            ["datasets", "download", "--api-key", "NOT_A_REAL_KEY"], label="download"
        )

    message = str(excinfo.value)
    assert "NCBI_API_KEY" in message
    assert "unset" in message          # the other way out, for an operator in a hurry


def test_the_same_failure_without_a_key_does_not_blame_the_key(runs):
    _calls, fake_run = runs
    fake_run.results = [ _result(1, GATEWAY_400) ]

    with pytest.raises(Exception) as excinfo:
        NCBIDatasets._run_with_retries(["datasets", "download"], label="download")

    assert "NCBI_API_KEY" not in str(excinfo.value)


@pytest.mark.parametrize("stderr", [
    "Error: [gateway] 429 Too Many Requests",     # the rate limiter: clears on its own
    "Error: [gateway] 502 Bad Gateway",
    "Error: [gateway] 503 Service Unavailable",
    "connection reset by peer",
])
def test_transient_failures_are_still_retried(runs, stderr):
    calls, fake_run = runs
    fake_run.results = [ _result(1, stderr), _result(1, stderr), _result(0, "") ]

    NCBIDatasets._run_with_retries(["datasets", "download"], label="download")
    assert len(calls) == 3


def test_the_api_key_never_reaches_the_log(capsys, runs):
    _calls, fake_run = runs
    fake_run.results = [ _result(0, "") ]

    NCBIDatasets._run_with_retries(
        ["datasets", "download", "--api-key", "s3cr3t-key-value"], label="download"
    )

    printed = capsys.readouterr().out
    assert "s3cr3t-key-value" not in printed
    assert "--api-key ***" in printed


def test_a_success_still_returns_the_completed_process(runs):
    calls, fake_run = runs
    fake_run.results = [ _result(0, "") ]

    result = NCBIDatasets._run_with_retries(["datasets", "download"], label="download")
    assert result.returncode == 0
    assert len(calls) == 1
