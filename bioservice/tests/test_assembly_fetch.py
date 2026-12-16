"""Downloading the assembly a FASTA submission names by accession.

A submitter may give an NCBI assembly accession instead of uploading a file.
The pipeline host downloads the package NCBI would have given them
(tools/NCBIDatasets.fetch_submission_assembly, POST /genomes/fetch-assembly) and
Rails takes the genome out of it as from an upload. What the submitter reads
when that cannot happen is the point of most of these: an accession NCBI does
not have, one too large, and NCBI out of reach are answers in their words, while
NCBI refusing our own request is a fault for us.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import NCBIDatasets  # noqa: E402

SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}

YEAST = {
    "reports": [{
        "accession": "GCF_000146045.2",
        "current_accession": "GCF_000146045.2",
        "organism": {"organism_name": "Saccharomyces cerevisiae S288C", "tax_id": 559292},
        "assembly_info": {"assembly_name": "R64", "assembly_status": "current"},
        "assembly_stats": {"total_sequence_length": "12071326"},
    }]
}


@pytest.fixture
def ncbi(monkeypatch):
    """A fake NCBI: a canned summary, and a download that writes the file it
    was asked for, recording every download command."""
    state = {"summary": YEAST, "downloads": [], "fail": None}

    def summary(accession):
        if isinstance(state["summary"], Exception):
            raise state["summary"]
        return state["summary"]

    def download(cmd, *, label, **_kwargs):
        state["downloads"].append(list(cmd))
        target = Path(cmd[cmd.index("--filename") + 1])
        target.write_bytes(b"PK\x03\x04 a package")
        if state["fail"]:
            raise state["fail"]

    monkeypatch.setattr(NCBIDatasets, "fetch_genome_summary", summary)
    monkeypatch.setattr(NCBIDatasets, "_run_with_retries", download)
    return state


def test_it_downloads_the_genome_package_to_the_path_given(ncbi, tmp_path):
    target = tmp_path / "job_abc" / "ncbi-GCF_000146045.2.zip"
    target.parent.mkdir()

    fetched = NCBIDatasets.fetch_submission_assembly("GCF_000146045.2", target, 10_000_000_000)

    assert target.read_bytes().startswith(b"PK\x03\x04")
    assert list(target.parent.iterdir()) == [target], "the partial file is renamed, not left beside it"
    assert fetched == {
        "zip_path": str(target), "organism_name": "Saccharomyces cerevisiae S288C",
        "assembly_name": "R64", "total_sequence_length": 12071326, "current_accession": "GCF_000146045.2",
    }
    [cmd] = ncbi["downloads"]
    assert cmd[:7] == ["datasets", "download", "genome", "accession", "GCF_000146045.2", "--include", "genome"]


def test_an_accession_ncbi_does_not_have_is_an_answer_and_nothing_is_downloaded(ncbi, tmp_path):
    ncbi["summary"] = {"total_count": 0}

    with pytest.raises(NCBIDatasets.AssemblyUnavailable) as excinfo:
        NCBIDatasets.fetch_submission_assembly("GCA_999999999.1", tmp_path / "x.zip")

    assert excinfo.value.reason == "not_found"
    assert "NCBI has no assembly GCA_999999999.1" in str(excinfo.value)
    assert ncbi["downloads"] == []


def test_an_assembly_over_the_limit_is_refused_before_it_is_downloaded(ncbi, tmp_path):
    with pytest.raises(NCBIDatasets.AssemblyUnavailable) as excinfo:
        NCBIDatasets.fetch_submission_assembly("GCF_000146045.2", tmp_path / "x.zip", 10_000_000)

    assert excinfo.value.reason == "too_large"
    assert str(excinfo.value) == "GCF_000146045.2 is 12.1 Mbp, more than the 10.0 Mbp a submission may hold."
    assert ncbi["downloads"] == []


def test_ncbi_out_of_reach_is_an_answer_and_leaves_no_partial_file(ncbi, tmp_path):
    ncbi["fail"] = Exception("datasets download failed after 4 attempts. Last stderr: 503")
    target = tmp_path / "x.zip"

    with pytest.raises(NCBIDatasets.AssemblyUnavailable) as excinfo:
        NCBIDatasets.fetch_submission_assembly("GCF_000146045.2", target)

    assert excinfo.value.reason == "unreachable"
    assert list(tmp_path.iterdir()) == []


def test_a_summary_lookup_that_times_out_is_unreachable(ncbi, tmp_path):
    ncbi["summary"] = TimeoutError("NCBI API is currently unavailable (timeout)")

    with pytest.raises(NCBIDatasets.AssemblyUnavailable) as excinfo:
        NCBIDatasets.fetch_submission_assembly("GCF_000146045.2", tmp_path / "x.zip")

    assert excinfo.value.reason == "unreachable"


def test_ncbi_refusing_our_request_is_our_fault_not_the_submitters(ncbi, tmp_path):
    ncbi["fail"] = NCBIDatasets.NCBIRejected("rejected by NCBI: [gateway] 400 Bad Request")

    with pytest.raises(NCBIDatasets.NCBIRejected):
        NCBIDatasets.fetch_submission_assembly("GCF_000146045.2", tmp_path / "x.zip")

    assert list(tmp_path.iterdir()) == []


def test_a_removed_job_directory_is_not_made_again(ncbi, tmp_path):
    """Cancelling removes the job's directory; the package must not recreate it."""
    with pytest.raises(FileNotFoundError):
        NCBIDatasets.fetch_submission_assembly("GCF_000146045.2", tmp_path / "job_gone" / "x.zip")

    assert list(tmp_path.iterdir()) == []
    assert ncbi["downloads"] == []


def test_a_malformed_accession_never_reaches_ncbi(ncbi, tmp_path):
    with pytest.raises(ValueError):
        NCBIDatasets.fetch_submission_assembly("GCF_146045.2; rm -rf /", tmp_path / "x.zip")

    assert ncbi["downloads"] == []


class TestEndpoint:
    @pytest.fixture
    def client(self):
        import main
        return TestClient(main.app)

    def test_it_answers_with_the_package(self, client, ncbi, tmp_path):
        target = tmp_path / "ncbi.zip"
        answer = client.post("/genomes/fetch-assembly", headers=SECRET, json={
            "accession": "GCF_000146045.2", "zip_path": str(target), "max_sequence_length": 10_000_000_000,
        })

        assert answer.status_code == 200
        body = answer.json()
        assert body["success"] is True and body["zip_path"] == str(target)
        assert body["organism_name"] == "Saccharomyces cerevisiae S288C"

    def test_an_unknown_accession_is_success_false_with_the_reason(self, client, ncbi, tmp_path):
        ncbi["summary"] = {"total_count": 0}

        body = client.post("/genomes/fetch-assembly", headers=SECRET, json={
            "accession": "GCA_999999999.1", "zip_path": str(tmp_path / "x.zip"),
        }).json()

        assert body["success"] is False and body["reason"] == "not_found"
        assert body["error"].startswith("NCBI has no assembly GCA_999999999.1")

    def test_a_refused_request_is_a_502(self, client, ncbi, tmp_path):
        ncbi["fail"] = NCBIDatasets.NCBIRejected("rejected by NCBI: [gateway] 400 Bad Request")

        answer = client.post("/genomes/fetch-assembly", headers=SECRET, json={
            "accession": "GCF_000146045.2", "zip_path": str(tmp_path / "x.zip"),
        })

        assert answer.status_code == 502

    def test_a_malformed_accession_is_refused_by_the_schema(self, client, ncbi, tmp_path):
        answer = client.post("/genomes/fetch-assembly", headers=SECRET, json={
            "accession": "GCF_146045", "zip_path": str(tmp_path / "x.zip"),
        })

        assert answer.status_code == 422
        assert ncbi["downloads"] == []

    def test_it_needs_the_secret(self, client, ncbi, tmp_path):
        answer = client.post("/genomes/fetch-assembly", json={
            "accession": "GCF_000146045.2", "zip_path": str(tmp_path / "x.zip"),
        })

        assert answer.status_code == 401
