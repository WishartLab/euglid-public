"""ClinVar annotation service backed by the Rails internal API.

Preserves the original class-method interface used by VCFileParser so the
VCF processing pipeline doesn't need changes. All queries are proxied to
Rails (POST /api/internal/clinvar/*) where the authoritative ClinVar data
lives in Postgres.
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


def _post(path: str, payload: dict[str, Any]) -> dict[str, Any]:
    url = f"{settings.rails_base_url}{path}"
    with httpx.Client(timeout=settings.http_timeout) as client:
        r = client.post(url, json=payload, headers=_headers())
        r.raise_for_status()
        return r.json()


class ClinVarService:
    """Drop-in replacement for the old Django ClinVarService.

    Only the methods actually called from VCFileParser are implemented.
    """

    @staticmethod
    def get_clinvar_matches_for_chrom(chrom: str, positions_or_keys) -> set:
        """Return the set of ``(pos, ref, alt)`` triples for this chromosome
        that have an exact match in ClinVar.

        Accepts either a list of integer positions or a list of
        ``(pos, ref, alt)`` triples (extra fields are ignored) so callers don't
        need to normalize before invoking.
        """
        if not positions_or_keys:
            return set()

        # Accept raw positions or (pos, ref, alt[, ...]) triples.
        positions: list[int] = []
        for item in positions_or_keys:
            if isinstance(item, (tuple, list)):
                positions.append(int(item[0]))
            else:
                positions.append(int(item))
        positions = sorted(set(positions))

        try:
            data = _post(
                "/api/internal/clinvar/matches_for_chrom",
                {"chrom": chrom, "positions": positions},
            )
        except httpx.HTTPError as exc:
            logger.warning("ClinVar matches_for_chrom failed: %s", exc)
            return set()

        keys_raw = data.get("matched_exact_keys", [])
        # Rails returns 4-tuples [chrom, pos, ref, alt]; VCFileParser expects the
        # 3-tuple form (pos, ref, alt) scoped to this chromosome.
        return {
            (int(k[1]), k[2], k[3])
            for k in keys_raw
            if len(k) >= 4 and k[0] == chrom
        }

    @staticmethod
    def batch_exact_lookup(keys: set[tuple]) -> dict[tuple, dict]:
        """Given a set of (chrom, pos, ref, alt), return a dict mapping key -> annotation dict."""
        if not keys:
            return {}
        try:
            data = _post(
                "/api/internal/clinvar/batch_exact_lookup",
                {"keys": [list(k) for k in keys]},
            )
            return {tuple(item["key"]): item["annotation"] for item in data.get("annotations", [])}
        except httpx.HTTPError as exc:
            logger.warning("ClinVar batch_exact_lookup failed: %s", exc)
            return {}

    @staticmethod
    def annotate_variants(variants: list[dict]) -> list[dict]:
        """Annotate a list of variant dicts (each with chrom/pos/ref/alt) by adding a 'clinvar' key."""
        if not variants:
            return []
        try:
            data = _post(
                "/api/internal/clinvar/annotate_variants",
                {"variants": variants},
            )
            return data.get("variants", variants)
        except httpx.HTTPError as exc:
            logger.warning("ClinVar annotate_variants failed: %s", exc)
            return variants
