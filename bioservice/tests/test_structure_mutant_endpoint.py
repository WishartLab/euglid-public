"""POST /structures/mutant: the HTTP contract a Sidekiq job calls.

The 200 case runs the real modeller through FastAPI's response model, so the
manifest and schemas.py cannot drift apart unnoticed.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

pytest.importorskip("openmm")

from services import structure_mutant  # noqa: E402

SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}
FIXTURE = Path(__file__).parent / "fixtures" / "structures" / "AF-Q8IUB3-F1-model_v6.cif"
TEMPLATE = "afdb/AF-Q8IUB3-F1-v6/model.cif"


@pytest.fixture
def client(tmp_path, monkeypatch):
    cache, uploads = tmp_path / "structures", tmp_path / "uploads"
    (cache / "afdb" / "AF-Q8IUB3-F1-v6").mkdir(parents=True)
    shutil.copy(FIXTURE, cache / TEMPLATE)
    uploads.mkdir()
    monkeypatch.setenv("STRUCTURE_CACHE_DIR", str(cache))
    monkeypatch.setattr("config.settings.uploads_dir", uploads)
    import main
    test_client = TestClient(main.app)
    test_client.uploads = uploads
    return test_client


def body(client, **changes):
    return {"template": TEMPLATE, "chain": "A", "residue": "70", "ref_aa": "MET", "alt_aa": "VAL",
            "out_dir": str(client.uploads / "job_abc" / "structures" / "allele_1"), "fingerprint": "fp-1", **changes}


def test_a_secret_is_required(client):
    assert client.post("/structures/mutant", json=body(client)).status_code == 401


def test_the_model_matches_the_published_contract(client):
    response = client.post("/structures/mutant", json=body(client), headers=SECRET)
    assert response.status_code == 200
    answer = response.json()
    assert answer["files"] == {"wt": "wt.cif", "mt": "mt.cif"}
    assert answer["mutation"]["alt"] == "VAL"
    assert "rmsd_local_heavy" in answer["metrics"]


@pytest.mark.parametrize("changes", [
    {"ref_aa": "LEU"},
    {"template": "../../etc/passwd"},
    {"out_dir": "/tmp/not-an-upload"},
])
def test_a_request_that_cannot_be_modelled_is_a_422_that_says_why(client, changes):
    response = client.post("/structures/mutant", json=body(client, **changes), headers=SECRET)
    assert response.status_code == 422
    assert response.json()["detail"]


@pytest.mark.parametrize("changes", [{"chain": "A;rm"}, {"template": "x y"}, {"ref_aa": "M"}])
def test_malformed_requests_are_refused_before_anything_runs(client, changes, monkeypatch):
    monkeypatch.setattr(structure_mutant, "build", lambda **_: pytest.fail("build was called"))
    assert client.post("/structures/mutant", json=body(client, **changes), headers=SECRET).status_code == 422


def test_a_failure_while_modelling_is_a_500_not_an_empty_answer(client, monkeypatch):
    def crash(*_args):
        raise RuntimeError("NaN in the minimiser")

    monkeypatch.setattr(structure_mutant, "_relax", crash)
    response = client.post("/structures/mutant", json=body(client, fingerprint="fp-crash",
                                                         out_dir=str(client.uploads / "job_abc" / "structures" / "crash")),
                           headers=SECRET)
    assert response.status_code == 500
    assert "could not be built" in response.json()["detail"]
    assert not (client.uploads / "job_abc" / "structures" / "crash").exists()
