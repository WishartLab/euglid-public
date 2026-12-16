"""Paged reads from the UniProt REST API (UniProtKB and UniParc).

A `/stream` endpoint returns a whole result set in one response. For a big
taxon that response takes ten minutes or more, and EBI cuts such connections
off: on 2026-09-29, human's UniProtKB set failed three streams in a row with
"Response ended prematurely", and yeast's took 8.5 minutes and one retry. A
retry started the download again from the beginning.

The `/search` endpoints return the same results a page at a time, and each page
names the next with a cursor (`Link: <...>; rel="next"`). A page that fails is
asked for again on its own, so a dropped connection costs one page instead of
the whole download.
"""
from __future__ import annotations

import logging
import time
from typing import Callable, Iterator

import requests

logger = logging.getLogger(__name__)

# The most UniProt serves in one page.
PAGE_SIZE = 500


class RetryablePageError(Exception):
    """A page that came back unusable in a way a second request can fix."""


def _get_page(get: Callable, url: str, params: dict | None, *, label: str, attempts: int,
              backoff: float, timeout: int, sleep: Callable[[float], None]) -> tuple[dict, requests.Response]:
    """One page as parsed JSON, asked for up to `attempts` times.

    A dropped connection, a timeout, a 429 or 5xx answer, or a body that does
    not parse are retried with growing waits (a 429's Retry-After wins). Any
    other 4xx means the request itself is wrong, and is raised at once.
    """
    last_error: Exception | None = None
    for attempt in range(1, attempts + 1):
        wait = backoff * attempt
        try:
            response = get(url, params=params, timeout=timeout)
            if response.status_code == 429 or response.status_code >= 500:
                retry_after = response.headers.get("Retry-After")
                if retry_after and str(retry_after).isdigit():
                    wait = max(wait, float(retry_after))
                raise RetryablePageError(f"HTTP {response.status_code}")
            response.raise_for_status()
            # Reading the whole body here is what surfaces a cut-off transfer
            # ("Response ended prematurely") inside the retry.
            payload = response.json()
            return payload, response
        except requests.HTTPError:
            raise
        except (requests.RequestException, RetryablePageError, ValueError) as exc:
            last_error = exc
            logger.warning("%s attempt %d/%d failed: %s", label, attempt, attempts, exc)
            if attempt < attempts:
                sleep(wait)
    raise RuntimeError(f"{label} failed after {attempts} attempts: {last_error}")


def get_json(url: str, params: dict, *, label: str, attempts: int = 5, backoff: float = 5.0,
             timeout: int = 120, get: Callable = requests.get,
             sleep: Callable[[float], None] = time.sleep) -> tuple[dict, requests.Response]:
    """One request with the same retries as a page: for the count UniProt answers
    in a header (`size=0`), which a run needs before it reads any page."""
    return _get_page(get, url, params, label=label, attempts=attempts, backoff=backoff,
                     timeout=timeout, sleep=sleep)


def iter_pages(url: str, params: dict, *, label: str, attempts: int = 5, backoff: float = 5.0,
               timeout: int = 300, get: Callable = requests.get,
               sleep: Callable[[float], None] = time.sleep) -> Iterator[tuple[list, requests.Response]]:
    """Yield `(results, response)` for each page of a search, in order.

    The first request carries `params` with `size=PAGE_SIZE`; every later one is
    the `next` link UniProt returned, which already holds the query and cursor.
    """
    next_url: str | None = url
    next_params: dict | None = {**params, "size": PAGE_SIZE}
    page = 0
    while next_url:
        page += 1
        payload, response = _get_page(get, next_url, next_params, label=f"{label} page {page}",
                                      attempts=attempts, backoff=backoff, timeout=timeout, sleep=sleep)
        yield payload.get("results", []), response
        next_url = (response.links or {}).get("next", {}).get("url")
        next_params = None


def fetch_all(url: str, params: dict, *, label: str, on_page: Callable[[list], None] | None = None,
              **options) -> dict:
    """Read every page of a search and return what describes the whole set.

    `on_page(results)` sees each page as it arrives, so a caller can fold a big
    set into its own structure instead of holding every raw entry. Returns
    `{"entries", "release", "pages"}`: the number of results read, the UniProt
    release (from the first page), and the page count.

    Raises RuntimeError when a page fails every attempt, or when the pages hold
    fewer results than the first page's `X-Total-Results` promised: a short read
    is an error, never a smaller answer.
    """
    total_expected = None
    release = None
    entries = 0
    pages = 0
    for results, response in iter_pages(url, params, label=label, **options):
        if pages == 0:
            release = response.headers.get("X-UniProt-Release")
            total = response.headers.get("X-Total-Results")
            total_expected = int(total) if total and str(total).isdigit() else None
        pages += 1
        entries += len(results)
        if on_page:
            on_page(results)
    if total_expected is not None and entries < total_expected:
        raise RuntimeError(f"{label}: read {entries} of the {total_expected} results UniProt reported")
    return {"entries": entries, "release": release, "pages": pages}
