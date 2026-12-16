"""Browser-ready answers about one published other-eukaryote result.

Rails checks who may read a result, turns a saved selection into its filters and
proxies these answers unchanged. They keep the shapes the results page and the
shared VariantController/VariantOverlay map stack already read: table rows as the
JSON pages held them, columnar map glyphs on absolute coordinates, fixed-width
density bins, and gene-track rows. Everything comes from the result's Parquet
tables (variants.eukaryote_tables) and its reference gene geometry.
"""
from __future__ import annotations

import json
import math
import threading
from collections import OrderedDict
from pathlib import Path

from pipelines.eukaryote_vcf import detail as read_detail
from pipelines.eukaryote_vcf import result_manifest
from variants.eukaryote_io import read_json, safe_path
from variants.eukaryote_map import link_hits
from variants.eukaryote_tables import MAP_DEFAULT_MAX, REGION_LIMIT, open_result

DENSITY_BINS = 1_000
MAP_GENES_MAX = 20_000
# VariantOverlay's glyph vocabulary: 0=SNP 1=INS 2=DEL 6=COMPLEX. Shape carries the
# allele class on the map; colour carries the impact.
GLYPH_SNP, GLYPH_INS, GLYPH_DEL, GLYPH_COMPLEX = 0, 1, 2, 6

_CACHE = OrderedDict()
_CACHE_LOCK = threading.Lock()
_CACHE_SIZE = 64


def _cached(tables, op, params, compute):
    """Answers for one result and one filter do not change until the manifest does,
    and the page asks for several of them at once: keep the recent ones."""
    key = (tables.version, op, json.dumps(params, sort_keys=True, default=str))
    with _CACHE_LOCK:
        if key in _CACHE:
            _CACHE.move_to_end(key)
            return _CACHE[key]
    value = compute()
    with _CACHE_LOCK:
        _CACHE[key] = value
        while len(_CACHE) > _CACHE_SIZE:
            _CACHE.popitem(last=False)
    return value


def _open(req):
    return open_result(result_manifest(req.job_id, req.manifest_path))


def _filters(req):
    return req.filters.model_dump(exclude_none=True, exclude_defaults=True)


def _lengths(tables):
    # Manifest order, which Rails' map manifest also reports offsets in.
    return {name: int(length) for name, length in tables.manifest["reference"]["contigs"].items()}


def _offsets(lengths):
    offsets, start = {}, 1
    for name, length in lengths.items():
        offsets[name] = start
        start += length
    return offsets


def _genome_index(tables):
    name = tables.manifest["files"].get("genome_map")
    if not name:
        return None
    index = read_json(safe_path(tables.base / name, tables.base))
    if index.get("schema_version") != 2:
        raise LookupError("Unsupported genome map format")
    return index


def _reference_genes(tables):
    return read_json(safe_path(tables.base / tables.manifest["files"]["reference_genes"], tables.base))


def _gene_hits(tables, filters):
    """The filtered set's gene counts, shared by the summary and the gene track (about
    a second for a broad filter on a catalogue-sized result)."""
    return _cached(tables, "gene_hits", filters, lambda: tables.gene_hits(filters))


# ---- table ------------------------------------------------------------------------

def summary(req):
    tables = _open(req)
    filters = _filters(req)
    def compute():
        answer = tables.summary(filters)
        answer["map"] = _map_summary(tables, filters)
        return answer
    return _cached(tables, "summary", filters, compute)


def _map_summary(tables, filters):
    index = _genome_index(tables)
    if index is None:
        return None
    if not filters:
        return {"gene_count": index["gene_count"], "affected_genes": index["affected_gene_count"],
                "unmapped_gene_annotations": index["unmapped_gene_annotations"]}
    counts, _, unresolved = link_hits(_reference_genes(tables), _gene_hits(tables, filters))
    return {"gene_count": index["gene_count"], "affected_genes": len(counts), "unmapped_gene_annotations": unresolved}


def rows(req):
    if req.page is None:
        raise ValueError("Page is required")
    return {"variants": _open(req).rows(_filters(req), req.page)}


def density(req):
    tables = _open(req)
    filters = _filters(req)
    return _cached(tables, "density", filters, lambda: tables.density(filters))


def position(req):
    if req.ordinal is None:
        raise ValueError("Ordinal is required")
    return _open(req).position(_filters(req), req.ordinal)


def detail(req):
    if req.ordinal is None:
        raise ValueError("Ordinal is required")
    tables = _open(req)
    if req.ordinal >= tables.manifest["total"]:
        raise ValueError("Variant is out of range")
    return read_detail(tables, req.ordinal)


# ---- map --------------------------------------------------------------------------

def _windows(lengths, offsets, start, end):
    """Absolute bounds, which may span contigs, back to per-contig 1-based intervals."""
    if start is None or end is None:
        return None
    windows = {}
    for name, length in lengths.items():
        first = offsets[name]
        last = first + length - 1
        if last < start or first > end:
            continue
        windows[name] = (max(start - first + 1, 1), min(end - first + 1, length))
    return windows


def _glyph(ref, alt):
    ref, alt = str(ref or ""), str(alt or "")
    if len(ref) == 1 and len(alt) == 1:
        return GLYPH_SNP
    if len(ref) < len(alt) and alt.startswith(ref):
        return GLYPH_INS
    if len(ref) > len(alt) and ref.startswith(alt):
        return GLYPH_DEL
    return GLYPH_COMPLEX


def map_variants(req):
    """Columnar glyphs, as the human map answers: the worker wants arrays it can
    transfer without re-walking. The impact rides in `suggested_classification`,
    the column VariantOverlay colours by."""
    tables = _open(req)
    lengths = _lengths(tables)
    offsets = _offsets(lengths)
    if (req.abs_start is None) != (req.abs_end is None) or (req.abs_start and req.abs_end < req.abs_start):
        raise ValueError("Invalid map bounds")
    limit = min(req.limit or MAP_DEFAULT_MAX, MAP_DEFAULT_MAX)
    found, truncated = tables.map_rows(_filters(req), _windows(lengths, offsets, req.abs_start, req.abs_end), limit,
                                       req.impacts)
    # `gene` and `effect` are the representative consequence's, which the map's
    # hover and the chromosome strip name, as the human map's columns do.
    columns = {"abs_pos": [], "abs_end": [], "type": [], "id": [], "ref": [], "alt": [],
               "suggested_classification": [], "clinvar_significance": [], "gene": [], "effect": []}
    for row in found:
        offset = offsets[row["contig"]]
        columns["abs_pos"].append(offset + row["position"] - 1)
        columns["abs_end"].append(offset + row["end"] - 1)
        columns["type"].append(_glyph(row["ref"], row["alt"]))
        columns["id"].append(row["ordinal"])
        columns["ref"].append(str(row["ref"])[:20])
        columns["alt"].append(str(row["alt"])[:20])
        columns["suggested_classification"].append(row["impact"])
        columns["clinvar_significance"].append(None)
        columns["gene"].append(row["gene"] or None)
        columns["effect"].append(row["consequence"] or None)
    return {"count": len(found), "truncated": truncated, "columns": columns}


def map_density(req):
    """Fixed-width bins over the whole reference, per contig, in the shape
    VariantOverlay#setDensity reads."""
    tables = _open(req)
    filters = _filters(req)
    def compute():
        lengths = _lengths(tables)
        size = max(math.ceil(sum(lengths.values()) / DENSITY_BINS), 1)
        bins = {name: [0] * math.ceil(length / size) for name, length in lengths.items()}
        for contig, counts in tables.map_density(filters, size, req.impacts).items():
            for index, count in counts.items():
                bins[contig][index] += count
        return {"bin_size": size, "max_density": max((max(values) for values in bins.values() if values), default=0),
                "bins": bins}
    return _cached(tables, "map_density", {"filters": filters, "impacts": req.impacts}, compute)


def _gene_rows(tables, filters, *, contig=None, first=None, last=None):
    """Reference genes with this filtered set's variant counts, in map page order."""
    index = _genome_index(tables)
    if index is None:
        raise LookupError("This result predates genome maps. Submit the VCF again to generate its reference gene tracks.")
    if filters:
        genes = _reference_genes(tables)
        counts, filter_ids, _ = link_hits(genes, _gene_hits(tables, filters))
        rows = ({**gene, "variant_count": counts[(gene["contig"], gene["id"])],
                 "filter_gene": filter_ids.get((gene["contig"], gene["id"]), gene["id"])} for gene in genes)
    else:
        def published():
            for page in index["gene_pages"]:
                if contig and page["contig"] != contig:
                    continue
                if first is not None and (page["end"] < first or page["start"] > last):
                    continue
                yield from read_json(safe_path(tables.base / page["file"], tables.base))
        rows = published()
    for gene in rows:
        if contig and gene["contig"] != contig:
            continue
        if first is not None and (gene["end"] < first or gene["start"] > last):
            continue
        yield gene


def map_genes(req):
    """The genes this set's variants are annotated to (or every reference gene, on
    request), in the field names VariantController's gene track reads. Capped,
    because a mammalian annotation carries tens of thousands of genes."""
    tables = _open(req)
    filters = _filters(req)
    def compute():
        genes, truncated = [], False
        for gene in _gene_rows(tables, filters):
            if not req.all_genes and not gene["variant_count"]:
                continue
            if len(genes) >= MAP_GENES_MAX:
                truncated = True
                break
            genes.append({"gene_id": gene["id"], "symbol": gene.get("name") or gene["id"], "chrom": gene["contig"],
                          "chromosome_accession": gene["contig"], "start": gene["start"], "stop": gene["end"],
                          "strand": -1 if gene.get("strand") == -1 else 1, "biotype": "gene",
                          "variant_count": gene["variant_count"], "filter_gene": gene.get("filter_gene") or gene["id"]})
        return {"genes": genes, "count": len(genes), "truncated": truncated, "all": req.all_genes}
    return _cached(tables, "map_genes", {"filters": filters, "all": req.all_genes}, compute)


def region(req):
    """Reference genes and variants in one contig interval, each capped, for the
    genome map JSON endpoint. Variants come back as table rows."""
    tables = _open(req)
    lengths = _lengths(tables)
    contig = req.region_contig
    if contig is not None and contig not in lengths:
        raise ValueError("Unknown contig")
    if contig is None and (req.region_start is not None or req.region_end is not None):
        raise ValueError("Select a contig for a map region")
    first = req.region_start or 1
    last = req.region_end or (lengths[contig] if contig else max(lengths.values(), default=1))
    if first < 1 or last < first or last > (lengths[contig] if contig else max(lengths.values(), default=1)):
        raise ValueError("Invalid map region")
    filters = _filters(req)
    genes, genes_truncated = [], False
    for gene in _gene_rows(tables, filters, contig=contig, first=first, last=last):
        if len(genes) >= REGION_LIMIT:
            genes_truncated = True
            break
        genes.append(gene)
    windows = {contig: (first, last)} if contig else {name: (first, min(last, length)) for name, length in lengths.items()}
    found, variants_truncated = tables.map_rows(filters, windows, REGION_LIMIT)
    variants = tables._fetch([row["ordinal"] for row in found]) if found else []
    index = _genome_index(tables)
    return {"reference": tables.manifest["reference"], "region": {"contig": contig, "start": first, "end": last},
            "genes": genes, "variants": variants, "limit": REGION_LIMIT,
            "genes_truncated": genes_truncated, "variants_truncated": variants_truncated,
            "total_variants": tables.manifest["total"], "total_genes": index["gene_count"],
            "affected_genes": index["affected_gene_count"],
            "unmapped_gene_annotations": index["unmapped_gene_annotations"]}
