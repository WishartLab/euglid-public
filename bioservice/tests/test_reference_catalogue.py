"""The Rails catalogue must be completely read before ranking can proceed."""
import httpx
import pytest

from clients import rails_client


def record(i):
    return {"accession_number": f"ACC{i}", "sourmash_signature_path": f"ref{i}.sig"}


def page(rows, total, cursor=None, through_id=999):
    return {"genomes": rows, "total": total, "next_after_id": cursor, "through_id": through_id}


def mock_pages(monkeypatch, responses):
    requests = []
    client_class = httpx.Client

    def respond(request):
        requests.append(request)
        response = responses[len(requests) - 1]
        if isinstance(response, int):
            return httpx.Response(response)
        return httpx.Response(200, json=response)

    monkeypatch.setattr(rails_client.httpx, "Client", lambda **kwargs: client_class(
        transport=httpx.MockTransport(respond), **kwargs
    ))
    return requests


def test_reads_every_page_and_keeps_the_fixed_upper_id(monkeypatch):
    rows = [record(i) for i in range(503)]
    requests = mock_pages(monkeypatch, [page(rows[:500], 503, 700), page(rows[500:], 503)])
    assert rails_client.list_reference_genomes() == rows
    assert dict(requests[0].url.params) == {"after_id": "0", "per_page": "500"}
    assert dict(requests[1].url.params) == {"after_id": "700", "per_page": "500", "through_id": "999"}
    assert all(r.headers["X-Bio-Service-Secret"] == rails_client.settings.bio_service_secret for r in requests)


def test_empty_catalogue(monkeypatch):
    mock_pages(monkeypatch, [page([], 0, through_id=0)])
    assert rails_client.list_reference_genomes() == []


def test_later_page_http_failure_raises(monkeypatch):
    mock_pages(monkeypatch, [page([record(1)], 2, 1), 503])
    with pytest.raises(httpx.HTTPStatusError):
        rails_client.list_reference_genomes()


@pytest.mark.parametrize("responses", [
    [{"genomes": [record(1)]}],  # old Rails deployment silently capped at 500
    [page([record(1)], 2)],  # truncated catalogue
    [page([record(1)], 2, 1), page([record(1)], 2)],  # duplicate
    [page([record(1)], 2, 1), page([record(2)], 3)],  # membership changed
    [page([record(1)], 2, 1), page([record(2)], 2, through_id=1000)],
    [page([record(1)], 3, 1), page([record(2)], 3, 1)],  # stuck cursor
    [page([], 1, 1)],
    [page([{"accession_number": "ACC1"}], 1)],
    [page([record(1)], True)],
    [page([record(1)], 1, 1000)],
])
def test_partial_or_malformed_catalogues_fail(monkeypatch, responses):
    mock_pages(monkeypatch, responses)
    with pytest.raises(ValueError):
        rails_client.list_reference_genomes()
