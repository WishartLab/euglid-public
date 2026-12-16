"""Assembly- and sequence-level metadata from the two NCBI Datasets reports.

Both reports are already fetched by every reference build — the assembly
summary (`datasets summary genome accession <acc>`) for the assembly-level gate
and the gene counts, the sequence report (`--report sequence`) for the contig
list — and until now most of what they carry was dropped:

* `assembly_stats` (N50/L50, contig and scaffold counts, ungapped length, GC%),
  `assembly_info` (release date, submitter, RefSeq category, assembly type) and
  `annotation_info` (provider, release name and date, BUSCO) describe the
  assembly the map is drawn from; the annotation release is what the
  gene-structure and variant-bundle passes are implicitly pinned to.
* Per sequence, `chr_name`, `ucsc_style_name`, `role`, `assembly_unit` and
  `assigned_molecule_location_type` are what let a contig be labelled `II` or
  `MT` instead of `NC_001134.8`, and an organelle be counted as one.

This module is pure: it turns report dicts into the records the build writes
and the `/process/assembly-metadata` backfill returns. Accessions stay the
keys throughout — a display name is never used to join anything (see
docs/NCBI_REFERENCE_DATA.md, "Sequence identifiers").
"""
from __future__ import annotations

from typing import Any, Iterable

# `datasets` serialises large integers as strings ("total_sequence_length":
# "12071326"); everything in this tuple is coerced to int when present.
_STATS_INT_FIELDS = (
    "atgc_count", "gc_count",
    "contig_l50", "contig_n50", "scaffold_l50", "scaffold_n50",
    "number_of_component_sequences", "number_of_contigs",
    "number_of_scaffolds", "number_of_organelles",
    "total_number_of_chromosomes", "total_sequence_length",
    "total_ungapped_length", "gaps_between_scaffolds_count",
)
_STATS_FLOAT_FIELDS = ("gc_percent", "genome_coverage")

# assembly_info keys worth keeping. `bioproject_lineage`, `biosample` and
# `comments` are large and free-text; `paired_assembly` already lands on the
# genome row as `paired_accession`.
_INFO_FIELDS = (
    "assembly_level", "assembly_method", "assembly_name", "assembly_status",
    "assembly_type", "bioproject_accession", "refseq_category", "release_date",
    "sequencing_tech", "submitter", "synonym", "description",
)

# annotation_info keys worth keeping. `stats` (gene counts) is read separately
# by `_extract_ncbi_report`; `busco` is a small dict and is kept whole.
_ANNOTATION_FIELDS = (
    "name", "provider", "pipeline", "method", "release_date",
    "release_version", "software_version", "status", "busco",
)

# Sequence-report fields copied onto each chromosome record, renamed to the
# `chromosomes` column they fill.
_SEQUENCE_FIELDS = {
    "chr_name": "name",
    "ucsc_style_name": "ucsc_name",
    "genbank_accession": "genbank_accession",
    "role": "role",
    "assembly_unit": "assembly_unit",
    "assigned_molecule_location_type": "molecule_type",
}

# `assigned_molecule_location_type` values that are not nuclear chromosomes.
# Anything else ("Chromosome", "Linkage Group", or absent) counts as nuclear.
ORGANELLE_MOLECULE_TYPES = frozenset({
    "Mitochondrion", "Chloroplast", "Plastid", "Apicoplast", "Kinetoplast",
    "Mitochondrial Plasmid", "Chromatophore", "Cyanelle", "Nucleomorph",
})


def _as_int(value: Any) -> int | None:
    if value is None or value == "":
        return None
    try:
        return int(value)
    except (TypeError, ValueError):
        try:
            return int(float(value))
        except (TypeError, ValueError):
            return None


def _as_float(value: Any) -> float | None:
    if value is None or value == "":
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def assembly_metadata_from_report(report: dict | None) -> dict:
    """Extract the persisted assembly/annotation metadata from one assembly
    report (`summary["reports"][0]`).

    Returns a dict with `assembly_stats`, `assembly_info`, `annotation_info`
    (each a dict, empty when the report lacks the block) and
    `annotation_release` (the annotation release name, or None). Keys are the
    NCBI names, so the stored JSON reads like the report it came from.
    """
    report = report or {}

    raw_stats = report.get("assembly_stats") or {}
    stats: dict[str, Any] = {}
    for key in _STATS_INT_FIELDS:
        val = _as_int(raw_stats.get(key))
        if val is not None:
            stats[key] = val
    for key in _STATS_FLOAT_FIELDS:
        val = _as_float(raw_stats.get(key))
        if val is not None:
            stats[key] = val

    raw_info = report.get("assembly_info") or {}
    info = {k: raw_info[k] for k in _INFO_FIELDS if raw_info.get(k) not in (None, "")}
    # Organelles are listed on the report root, not under assembly_info, but
    # they describe the assembly, so they live with it.
    organelles = report.get("organelle_info")
    if organelles:
        info["organelles"] = [
            {k: v for k, v in (o or {}).items() if k in ("description", "submitter", "total_seq_length")}
            for o in organelles
        ]

    raw_ann = report.get("annotation_info") or {}
    annotation = {k: raw_ann[k] for k in _ANNOTATION_FIELDS if raw_ann.get(k) not in (None, "")}

    return {
        "assembly_stats": stats,
        "assembly_info": info,
        "annotation_info": annotation,
        "annotation_release": annotation.get("name") or None,
    }


def normalize_sequence_rows(rows: Iterable[dict]) -> list[dict]:
    """Turn raw sequence-report rows into chromosome metadata records.

    Every record carries `chr_accession` (the RefSeq accession — the key the
    `chromosomes` table uses) when the report has one, plus the display and
    classification fields under their column names, `length` and NCBI's
    `sort_order`. Rows without any accession are dropped: there is nothing to
    join them to.
    """
    out: list[dict] = []
    for row in rows or []:
        row = row or {}
        refseq = row.get("refseq_accession") or None
        genbank = row.get("genbank_accession") or None
        if not refseq and not genbank:
            continue
        rec: dict[str, Any] = {"chr_accession": refseq}
        for src, dst in _SEQUENCE_FIELDS.items():
            val = row.get(src)
            # NCBI pads some names: GCF_029169275.2 has chr_name " LG1".
            if isinstance(val, str):
                val = val.strip()
            rec[dst] = val if val not in (None, "") else None
        rec["length"] = _as_int(row.get("length"))
        rec["sort_order"] = _as_int(row.get("sort_order"))
        out.append(rec)
    return out


def is_organelle(molecule_type: str | None) -> bool:
    return bool(molecule_type) and molecule_type in ORGANELLE_MOLECULE_TYPES


def index_by_accession(records: Iterable[dict]) -> dict[str, dict]:
    """Map both the RefSeq and the GenBank accession of each record to it, so a
    contig persisted under either (GCA-built genomes carry GenBank ids) finds
    its metadata."""
    index: dict[str, dict] = {}
    for rec in records:
        for key in (rec.get("chr_accession"), rec.get("genbank_accession")):
            if key:
                index.setdefault(key, rec)
    return index


def attach_sequence_metadata(chromosome: dict, records_by_accession: dict[str, dict]) -> dict:
    """Copy the sequence-report fields onto a build's per-chromosome dict
    (keyed by its FASTA record id) in place. Unmatched contigs are left as
    they were, so a genome the report does not describe still builds."""
    rec = records_by_accession.get(chromosome.get("chr_accession"))
    if rec:
        for column in _SEQUENCE_FIELDS.values():
            if rec.get(column) is not None:
                chromosome[column] = rec[column]
    return chromosome


CHROMOSOME_METADATA_COLUMNS = tuple(_SEQUENCE_FIELDS.values())
