"""InterPro matches for a taxon's RefSeq proteins, taken from UniParc.

UniParc archives every RefSeq protein, and InterPro runs its member databases
(Pfam, CDD, SMART, PROSITE, PANTHER, ...) over UniParc's sequences: these are
the precalculated matches InterProScan's own lookup service returns. So the
domains InterProScan would compute for a RefSeq proteome already exist at EBI,
and one paged search per taxon fetches them (tools/uniprot_rest.py). A protein from `protein.faa`
finds its entry by sequence checksum, which is UniParc's own key, so the
positions are on exactly that sequence.

Measured 2026-09-29 on strawberry (GCF_000184155.1), a genome with 101 UniProtKB
entries: 34,458 UniParc entries in 120 s (6 MB gzipped); all 23,319 RefSeq
proteins had an entry, and 97.5% of coding genes' representative protein had at
least one match. Human's RefSeq set is 176,359 entries.
"""
from __future__ import annotations

import logging
import os
import time
from pathlib import Path

import requests
from Bio.SeqUtils.CheckSum import crc64

from tools import uniprot_rest

logger = logging.getLogger(__name__)

UNIPARC_SEARCH_URL = "https://rest.uniprot.org/uniparc/search"
INTERPRO2GO_URL = "https://ftp.ebi.ac.uk/pub/databases/interpro/current_release/interpro2go"
GO_OBO_URL = "https://purl.obolibrary.org/obo/go/go-basic.obo"

# InterPro's member databases, as UniParc names them. Requesting them as
# fields is what makes the search return `sequenceFeatures`.
MEMBER_DATABASES = (
    "CDD", "Gene3D", "HAMAP", "PANTHER", "Pfam", "PIRSF", "PRINTS", "PROSITE",
    "SFLD", "SMART", "SUPFAM", "NCBIfam", "FunFam",
)

# The mapping files change with each InterPro and GO release; a month-old copy
# is current enough for electronic annotation.
CACHE_MAX_AGE_S = 30 * 24 * 3600

GO_ASPECTS = {
    "biological_process": "P",
    "molecular_function": "F",
    "cellular_component": "C",
}


def sequence_key(sequence: str) -> tuple[str, int]:
    """UniParc's identity for a protein: CRC64 of the sequence and its length.

    A trailing stop (`*`) is not part of the protein, and RefSeq FASTA does not
    always omit it.
    """
    seq = sequence.upper().rstrip("*")
    return crc64(seq).removeprefix("CRC-"), len(seq)


def _get_with_retries(url: str, *, params: dict | None = None, timeout: int, attempts: int = 3,
                      label: str) -> requests.Response:
    last_error: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            response = requests.get(url, params=params, timeout=timeout)
            if response.status_code == 200:
                return response
            last_error = RuntimeError(f"HTTP {response.status_code}: {response.text[:300]}")
        except requests.RequestException as exc:
            last_error = exc
        logger.warning("%s attempt %d/%d failed: %s", label, attempt, attempts, last_error)
        if attempt < attempts:
            time.sleep(10 * attempt)
    raise RuntimeError(f"{label} failed after {attempts} attempts: {last_error}")


def fetch_refseq_matches(taxon_id: int) -> tuple[dict[tuple[str, int], list[dict]], dict]:
    """Every InterPro member match on the taxon's RefSeq proteins.

    Returns ``({(crc64, length): [match, ...]}, meta)``. A match is
    ``{"db", "id", "interpro", "name", "locations": [[start, end], ...]}``;
    `interpro` and `name` are the InterPro entry the signature is integrated
    into, None for an unintegrated one. `meta` carries the entry count and the
    UniProt release the matches come from.

    Read a page at a time and folded into the table as each page arrives, so a
    dropped connection costs one page and human's 176k entries are never held
    as raw JSON all at once.
    """
    # Not `active:RefSeq`: UniParc marks a protein inactive once NCBI replaces it,
    # and a genome built on an older annotation still uses it. On strawberry
    # (annotated 2011) that filter lost the matches for 26% of coding genes.
    query = f"(taxonomy_id:{taxon_id}) AND (database:RefSeq)"
    params = {
        "query": query,
        "format": "json",
        "fields": "upi,checksum,length," + ",".join(MEMBER_DATABASES),
    }
    label = f"UniParc RefSeq matches for taxon {taxon_id}"
    started = time.monotonic()
    matches: dict[tuple[str, int], list[dict]] = {}

    def add(results: list) -> None:
        for entry in results:
            sequence = entry.get("sequence") or {}
            key = (sequence.get("crc64"), sequence.get("length"))
            if not key[0] or not key[1]:
                continue
            matches[key] = [
                {
                    "db": feature.get("database"),
                    "id": feature.get("databaseId"),
                    "interpro": (feature.get("interproGroup") or {}).get("id"),
                    "name": (feature.get("interproGroup") or {}).get("name"),
                    "locations": [
                        [loc.get("start"), loc.get("end")]
                        for loc in feature.get("locations") or []
                        if loc.get("start") is not None and loc.get("end") is not None
                    ],
                }
                for feature in entry.get("sequenceFeatures") or []
            ]

    read = uniprot_rest.fetch_all(UNIPARC_SEARCH_URL, params, label=label, on_page=add)
    meta = {
        "uniparc_entries": len(matches),
        "uniprot_release": read["release"],
        "pages": read["pages"],
        "seconds": round(time.monotonic() - started, 1),
    }
    logger.info("%s: %s", label, meta)
    return matches, meta


def _cached_download(url: str, path: Path) -> Path:
    if path.exists() and time.time() - path.stat().st_mtime < CACHE_MAX_AGE_S:
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    response = _get_with_retries(url, timeout=600, label=f"download {url}")
    partial = path.with_suffix(path.suffix + ".partial")
    partial.write_bytes(response.content)
    os.replace(partial, path)
    return path


def parse_go_obo(text: str) -> dict[str, tuple[str, str]]:
    """GO id -> (aspect letter, term name), from `go-basic.obo`."""
    terms: dict[str, tuple[str, str]] = {}
    current: dict[str, str] = {}

    def keep():
        aspect = GO_ASPECTS.get(current.get("namespace", ""))
        if current.get("id", "").startswith("GO:") and aspect and current.get("is_obsolete") != "true":
            terms[current["id"]] = (aspect, current.get("name", ""))

    for line in text.splitlines():
        if line.startswith("["):
            keep()
            current = {} if line.strip() == "[Term]" else {"skip": "1"}
            continue
        if "skip" in current:
            continue
        key, sep, value = line.partition(": ")
        if sep and key in ("id", "name", "namespace", "is_obsolete"):
            current[key] = value.strip()
    keep()
    return terms


def parse_interpro2go(text: str, go_terms: dict[str, tuple[str, str]]) -> dict[str, list[dict]]:
    """InterPro entry -> GO terms, each `{id, term, aspect}`.

    Lines read `InterPro:IPR000003 Retinoid X receptor/HNF4 > GO:DNA binding ;
    GO:0003677`. The file carries no aspect, so it comes from the ontology; a
    term the ontology no longer has (obsoleted since InterPro's release) is
    dropped rather than filed under a guessed aspect.
    """
    mapping: dict[str, list[dict]] = {}
    for line in text.splitlines():
        if not line.startswith("InterPro:"):
            continue
        head, _, go_id = line.rpartition(";")
        go_id = go_id.strip()
        interpro = head.split()[0].removeprefix("InterPro:")
        aspect_term = go_terms.get(go_id)
        if not aspect_term:
            continue
        aspect, term = aspect_term
        mapping.setdefault(interpro, []).append({"id": go_id, "term": term, "aspect": aspect})
    return mapping


def load_interpro2go(cache_dir: Path) -> tuple[dict[str, list[dict]], dict]:
    """InterPro -> GO terms with aspects, from files cached under `cache_dir`."""
    obo = _cached_download(GO_OBO_URL, cache_dir / "go-basic.obo")
    i2g = _cached_download(INTERPRO2GO_URL, cache_dir / "interpro2go")
    go_terms = parse_go_obo(obo.read_text(encoding="utf-8"))
    i2g_text = i2g.read_text(encoding="utf-8")
    mapping = parse_interpro2go(i2g_text, go_terms)
    release = next((line.split(":", 1)[1].strip() for line in i2g_text.splitlines()[:10]
                    if line.startswith("!") and "date" in line.lower() and ":" in line), None)
    return mapping, {"interpro2go_entries": len(mapping), "interpro2go_date": release}
