"""POST /structures/resolve: the HTTP contract Rails calls.

The 200 case runs the real resolver (with the fake sources of
test_structure_resolve) through FastAPI's response model, so the resolver's
output and schemas.py cannot drift apart unnoticed.
"""
from __future__ import annotations

from functools import partial
from types import SimpleNamespace

import pytest
from fastapi.testclient import TestClient

from services import structure_cache, structure_resolve
from tests.test_structure_resolve import ACC, OURS, POS, REF, both_tiers
from tools.structure_sources import StructureSourceError

SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}
BODY = {"uniprot_accession": ACC, "sequence": OURS + "*", "position": POS, "ref_aa": REF}


@pytest.fixture
def client():
    import main
    return TestClient(main.app)


@pytest.fixture
def real_resolver(tmp_path, monkeypatch):
    sources = both_tiers()
    cache = SimpleNamespace(
        cached_lookup=partial(structure_cache.cached_lookup, root=tmp_path),
        cached_file=partial(structure_cache.cached_file, root=tmp_path, download=sources.download),
        REFRESH_DAYS=30,
    )
    monkeypatch.setattr(structure_resolve, "resolve",
                        partial(structure_resolve.resolve, sources=sources, cache=cache))
    return sources


def test_a_secret_is_required(client):
    assert client.post("/structures/resolve", json=BODY).status_code == 401


def test_the_answer_matches_the_published_contract(client, real_resolver):
    response = client.post("/structures/resolve", json=BODY, headers=SECRET)

    assert response.status_code == 200
    answer = response.json()
    assert [s["tier"] for s in answer["structures"]] == ["experimental", "predicted"]
    assert answer["structures"][0]["residue"]["label_seq_id"] == 51
    assert answer["superposition"]["fit_scope"] in ("neighbourhood", "whole chain")
    assert len(answer["superposition"]["matrix"]) == 16


@pytest.mark.parametrize("change", [
    {"uniprot_accession": "../../etc"},
    {"uniprot_accession": "not-an-accession"},
    {"uniprot_isoform": "P12345-two"},
    {"sequence": "MKV; DROP"},
    {"position": 0},
])
def test_malformed_requests_are_refused_before_anything_is_fetched(client, change, monkeypatch):
    monkeypatch.setattr(structure_resolve, "resolve", lambda **_: pytest.fail("resolve was called"))
    response = client.post("/structures/resolve", json={**BODY, **change}, headers=SECRET)
    assert response.status_code == 422


def test_a_variant_that_disagrees_with_the_protein_is_a_422(client, monkeypatch):
    def disagree(**_):
        raise ValueError("our protein does not have Trp at residue 60")

    monkeypatch.setattr(structure_resolve, "resolve", disagree)
    response = client.post("/structures/resolve", json=BODY, headers=SECRET)
    assert response.status_code == 422
    assert "does not have Trp" in response.json()["detail"]


def test_unreachable_sources_are_a_502_not_an_empty_answer(client, monkeypatch):
    def unreachable(**_):
        raise StructureSourceError("PDBe unreachable; AlphaFold DB unreachable")

    monkeypatch.setattr(structure_resolve, "resolve", unreachable)
    response = client.post("/structures/resolve", json=BODY, headers=SECRET)
    assert response.status_code == 502
    assert "Structure sources unavailable" in response.json()["detail"]


def test_a_whole_protein_answer_matches_the_published_contract(client, real_resolver):
    body = {"uniprot_accession": ACC, "sequence": OURS + "*"}
    response = client.post("/structures/resolve", json=body, headers=SECRET)

    assert response.status_code == 200
    answer = response.json()
    assert answer["position"] is None
    assert [s["residue"] for s in answer["structures"]] == [None, None]
    assert answer["structures"][0]["coverage"]["first"] == 10
    assert answer["pdb_candidates"][0]["id"] == "1ABC"
    assert answer["superposition"]["fit_scope"] == "whole chain"
