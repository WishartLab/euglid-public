"""Paged reads from UniProt: what a dropped page costs, and what counts as done.

Written after human's gene records failed on 2026-09-29: the one-request
UniProtKB stream was cut off three times in a row ("Response ended
prematurely"), and each retry restarted the download from the first entry.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import uniprot_rest  # noqa: E402


class Page:
    """Enough of a requests.Response for the pager."""

    def __init__(self, results, *, next_url=None, status=200, headers=None, body_error=None):
        self.results = results
        self.status_code = status
        self.headers = headers or {}
        self.links = {"next": {"url": next_url}} if next_url else {}
        self.body_error = body_error

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"HTTP {self.status_code}")

    def json(self):
        if self.body_error:
            raise self.body_error
        return {"results": self.results}


def server(*answers):
    """A fake requests.get serving `answers` in order; records each request."""
    calls = []

    def get(url, params=None, timeout=None):
        calls.append((url, params))
        answer = answers[len(calls) - 1]
        if isinstance(answer, Exception):
            raise answer
        return answer

    return get, calls


FIRST = {"X-Total-Results": "5", "X-UniProt-Release": "2026_03"}


def read(get, **options):
    got = []
    meta = uniprot_rest.fetch_all("https://rest.uniprot.org/uniprotkb/search", {"query": "q"},
                                  label="test", on_page=got.extend, get=get, sleep=lambda _s: None,
                                  **options)
    return got, meta


def test_follows_the_cursor_to_the_last_page():
    get, calls = server(
        Page([1, 2], next_url="https://next/2", headers=FIRST),
        Page([3, 4], next_url="https://next/3"),
        Page([5]),
    )
    got, meta = read(get)
    assert got == [1, 2, 3, 4, 5]
    assert meta == {"entries": 5, "release": "2026_03", "pages": 3}
    # The first request asks for full pages; later ones are UniProt's own links.
    assert calls[0] == ("https://rest.uniprot.org/uniprotkb/search", {"query": "q", "size": 500})
    assert calls[1:] == [("https://next/2", None), ("https://next/3", None)]


def test_a_dropped_page_is_fetched_again_without_restarting_the_download():
    get, calls = server(
        Page([1, 2], next_url="https://next/2", headers=FIRST),
        requests.exceptions.ChunkedEncodingError("Response ended prematurely"),
        Page([3, 4], next_url="https://next/3"),
        Page([], body_error=ValueError("truncated JSON")),
        Page([5]),
    )
    got, _meta = read(get)
    assert got == [1, 2, 3, 4, 5]
    assert [url for url, _ in calls] == [
        "https://rest.uniprot.org/uniprotkb/search", "https://next/2", "https://next/2",
        "https://next/3", "https://next/3",
    ]


def test_a_page_that_keeps_failing_fails_the_read():
    get, _calls = server(
        Page([1, 2], next_url="https://next/2", headers=FIRST),
        *[requests.exceptions.ConnectionError("reset")] * 3,
    )
    with pytest.raises(RuntimeError, match="test page 2 failed after 3 attempts"):
        read(get, attempts=3)


def test_a_rejected_query_is_not_retried():
    get, calls = server(Page([], status=400))
    with pytest.raises(requests.HTTPError):
        read(get)
    assert len(calls) == 1


def test_rate_limits_and_server_errors_are_waited_out(monkeypatch):
    waits = []
    get, _calls = server(
        Page([], status=429, headers={"Retry-After": "30"}),
        Page([], status=503),
        Page([1, 2, 3, 4, 5], headers=FIRST),
    )
    uniprot_rest.fetch_all("u", {}, label="test", get=get, sleep=waits.append, backoff=5)
    # Retry-After wins over the shorter backoff; then 5 s x attempt 2.
    assert waits == [30.0, 10]


def test_fewer_results_than_uniprot_promised_is_an_error_not_a_smaller_answer():
    get, _calls = server(Page([1, 2], headers=FIRST))
    with pytest.raises(RuntimeError, match="read 2 of the 5 results"):
        read(get)


def test_a_single_request_is_retried_like_a_page():
    # The taxon count goes first; a 503 there failed a genome in the 2026-09-30 run.
    get, calls = server(Page([], status=503), Page([], headers={"X-Total-Results": "42"}))
    _payload, response = uniprot_rest.get_json("u", {"size": 0}, label="count", get=get, sleep=lambda _s: None)
    assert response.headers["X-Total-Results"] == "42"
    assert len(calls) == 2
