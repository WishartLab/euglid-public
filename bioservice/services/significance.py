"""
Variant significance classification.

A single pluggable decision point for "should this variant be shown on the
CGView map by default?". Today the only criterion is ClinVar clinical
significance: a variant is *significant* when it has a ClinVar match whose
CLNSIG is anything other than purely benign / no-information. That keeps
Pathogenic, Likely pathogenic, Uncertain significance (VUS), Conflicting,
drug_response, risk_factor, etc. and drops Benign / Likely benign.

Future criteria (gnomAD rarity, in-silico pathogenicity predictions) should be
added to ``is_significant`` / ``significance_reason`` so the rest of the
pipeline and the frontend need no changes.

ClinVar CLNSIG is written with underscores and may combine interpretations with
``/`` (e.g. ``Benign/Likely_benign``, ``Pathogenic/Likely_pathogenic``) or
commas, so we split on those separators but NOT on ``_`` (which is part of a
single token like ``likely_benign``).
"""

from typing import Optional
import re

# Tokens that, on their own, mean "not worth surfacing on the map".
_BENIGN_TOKENS = {"benign", "likely benign"}

# Tokens that carry no actionable interpretation. Ignored when deciding
# significance (a value made up only of these is not significant).
_NO_INFO_TOKENS = {
    "", ".", "not provided", "not_provided", "other",
    "no classification provided", "no classifications from unflagged records",
    "association not found",
}

# CLNSIG combines multiple interpretations with these separators.
_SEP_RE = re.compile(r"[\/,|&]+")


def _tokens(clinical_significance: Optional[str]) -> list[str]:
    if not clinical_significance:
        return []
    raw = _SEP_RE.split(str(clinical_significance))
    return [t.strip().lower().replace("_", " ").strip() for t in raw]


def is_significant(clinical_significance: Optional[str]) -> bool:
    """
    True when a ClinVar clinical significance string should be shown on the
    map by default. Pure-benign and no-information values return False.
    """
    meaningful = [t for t in _tokens(clinical_significance) if t not in _NO_INFO_TOKENS]
    if not meaningful:
        return False
    # Significant unless every meaningful token is benign.
    return any(t not in _BENIGN_TOKENS for t in meaningful)


def significance_reason(clinical_significance: Optional[str]) -> str:
    """
    Short, extensible reason tag for why a variant is significant, e.g.
    ``"clinvar:Pathogenic"``. Empty string when not significant.
    """
    if is_significant(clinical_significance):
        return f"clinvar:{clinical_significance}"
    return ""
