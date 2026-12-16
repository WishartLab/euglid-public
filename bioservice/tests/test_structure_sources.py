"""Reading PDBe and AlphaFold DB: what counts as "nothing", what counts as an
error, and what a download leaves on disk.

The fixtures are the sources' real answers of 2026-11-17, trimmed to the fields
the service reads: PDBe's entries for NELFCD (Q8IXH7) and AlphaFold DB's models
for LAMA5 (O15230), whose only model is of isoform 2.
"""
from __future__ import annotations

import gzip
import io
import json
from pathlib import Path

import pytest
import requests

from tools import structure_sources
from tools.structure_sources import StructureSourceError

FIXTURES = Path(__file__).parent / "fixtures" / "structures"


class Answer:
    """Enough of a requests.Response for these clients."""

    def __init__(self, status=200, payload=None, body=b"", headers=None):
        self.status_code = status
        self.payload = payload
        self.headers = headers or {}
        self.links = {}
        self.raw = io.BytesIO(body)

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}", response=self)

    def json(self):
        return self.payload


def server(*answers):
    calls = []

    def get(url, params=None, timeout=None, stream=False):
        calls.append(url)
        answer = answers[min(len(calls), len(answers)) - 1]
        if isinstance(answer, Exception):
            raise answer
        return answer

    return get, calls


def no_sleep(_seconds):
    pass


def test_pdbe_entries_returns_the_protein_answer():
    payload = json.loads((FIXTURES / "pdbe_unipdb_Q8IXH7.json").read_text())
    get, calls = server(Answer(payload=payload))

    entries = structure_sources.pdbe_entries("Q8IXH7", get=get, sleep=no_sleep)

    assert calls == ["https://www.ebi.ac.uk/pdbe/graph-api/uniprot/unipdb/Q8IXH7"]
    assert entries["length"] == len(entries["sequence"]) == 590
    assert [e["accession"] for e in entries["data"]] == ["5l3x", "8uis", "8jj6"]


def test_a_protein_with_no_structure_is_none_not_an_error():
    get, _ = server(Answer(status=404))
    assert structure_sources.pdbe_entries("P00001", get=get, sleep=no_sleep) is None

    get, _ = server(Answer(status=404))
    assert structure_sources.alphafold_models("Q8WZ42", get=get, sleep=no_sleep) == []


def test_an_unreachable_source_is_an_error_after_retries():
    get, calls = server(requests.ConnectionError("reset"))
    with pytest.raises(StructureSourceError, match="PDBe entries for Q8IXH7"):
        structure_sources.pdbe_entries("Q8IXH7", get=get, sleep=no_sleep)
    assert len(calls) == 3


def test_a_failing_source_is_retried_then_raised():
    get, calls = server(Answer(status=503), Answer(status=503), Answer(status=503))
    with pytest.raises(StructureSourceError):
        structure_sources.alphafold_models("Q07973", get=get, sleep=no_sleep)
    assert len(calls) == 3


def test_an_answer_of_the_wrong_shape_is_an_error():
    get, _ = server(Answer(payload={"unexpected": True}))
    with pytest.raises(StructureSourceError, match="unexpected answer"):
        structure_sources.alphafold_models("Q07973", get=get, sleep=no_sleep)

    get, _ = server(Answer(payload={"P99999": {}}))
    with pytest.raises(StructureSourceError, match="unexpected answer"):
        structure_sources.pdbe_entries("Q8IXH7", get=get, sleep=no_sleep)


def test_alphafold_models_include_isoform_models():
    payload = json.loads((FIXTURES / "afdb_prediction_O15230.json").read_text())
    get, _ = server(Answer(payload=payload))

    models = structure_sources.alphafold_models("O15230", get=get, sleep=no_sleep)

    # LAMA5's canonical protein is 3,695 residues, beyond what AlphaFold DB
    # predicts; the answer for the entry is its 561-residue isoform 2.
    assert [m["modelEntityId"] for m in models] == ["AF-O15230-2-F1"]
    assert len(models[0]["sequence"]) == 561


def test_requests_name_the_service():
    # AlphaFold DB's file host refuses curl's default User-Agent with a 403.
    assert structure_sources._get.keywords["headers"]["User-Agent"].startswith("EUGLID-bioservice/")


def test_download_writes_the_whole_file_or_nothing(tmp_path):
    dest = tmp_path / "pdb" / "5l3x" / "entry.cif"
    get, _ = server(Answer(body=gzip.compress(b"data_5L3X\n_entry.id 5L3X\n")))

    size = structure_sources.download("https://example.test/5l3x.cif.gz", dest, gunzip=True, get=get)

    assert dest.read_bytes() == b"data_5L3X\n_entry.id 5L3X\n"
    assert size == dest.stat().st_size
    assert [p.name for p in dest.parent.iterdir()] == ["entry.cif"]


def test_a_failed_download_leaves_no_file(tmp_path):
    dest = tmp_path / "afdb" / "model.cif"
    get, _ = server(Answer(status=403))

    with pytest.raises(StructureSourceError, match="download of"):
        structure_sources.download("https://example.test/model.cif", dest, get=get)

    assert list(dest.parent.iterdir()) == []


def test_a_file_too_large_to_show_is_refused(tmp_path):
    dest = tmp_path / "pdb" / "huge" / "entry.cif"
    get, _ = server(Answer(body=b"x" * 5000))

    with pytest.raises(StructureSourceError, match="too large to show"):
        structure_sources.download("https://example.test/huge.cif", dest, max_bytes=1000, get=get)

    assert not dest.exists()
    assert list(dest.parent.iterdir()) == []


def test_an_empty_download_is_an_error(tmp_path):
    dest = tmp_path / "model.cif"
    get, _ = server(Answer(body=b""))

    with pytest.raises(StructureSourceError, match="was empty"):
        structure_sources.download("https://example.test/model.cif", dest, get=get)
    assert not dest.exists()


def test_downloaded_files_are_readable_like_the_rest_of_the_data(tmp_path):
    # mkstemp creates its file 0600 and the rename would keep it; anything else
    # reading the shared data directory (an operator, a backup) would be refused.
    dest = tmp_path / "afdb" / "model.cif"
    get, _ = server(Answer(body=b"data_AF\n"))

    structure_sources.download("https://example.test/model.cif", dest, get=get)

    assert dest.stat().st_mode & 0o777 == 0o644
