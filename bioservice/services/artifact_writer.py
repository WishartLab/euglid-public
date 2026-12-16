"""Writers for the per-genome artifacts the Rails `PipelineArtifactIngester`
streams into Postgres: ``chromosomes.jsonl``, ``genes.jsonl``, and
``genome_summary.json``. The reference-genome pipeline emits them.

Per-base A/C/T/G counts are passed through when the caller has them. They used
to be left out on the principle that Postgres would recompute them from the
loaded sequences — which stopped being possible when `chromosomes.sequence` was
dropped in favour of the on-disk reference FASTA, so whoever last held the bases
in memory is now the one that counts them. Per-protein ratios are still
recomputed in SQL, from `genes.protein_sequence`, which was not dropped.
"""
from __future__ import annotations

import json

from schemas import GenomeSummaryPayload
from services.assembly_metadata import CHROMOSOME_METADATA_COLUMNS

# Known top-level fields on a gene record. Anything else on a raw gene dict flows
# into the per-gene `extra` sub-hash so the Ruby ingester (which column-whitelists
# against the Gene model) can still pick it up.
# Per-contig tallies a caller may have computed while it held the sequence.
# Written at the top level of the record so the Ruby ingester can assign them
# straight to the Chromosome columns of the same name.
_CHROMOSOME_COUNTS = (
    "adenine_count", "cytosine_count", "thymine_count", "guanine_count",
)

# Fields the chromosome record carries itself; everything else on the raw dict
# flows into `meta`. `fna_path` is a path inside the build's work directory,
# which is deleted before Rails reads any of this, so it is dropped outright.
_CHROMOSOME_TOP_LEVEL = {
    "chr_accession", "sequence", "sequence_length", "length", "fna_path",
    *_CHROMOSOME_COUNTS,
    *CHROMOSOME_METADATA_COLUMNS,
}

KNOWN_GENE_FIELDS = {
    "gene_id", "symbol", "name", "gene_type", "locus_tag", "start", "stop",
    "orientation", "chromosome_accession", "chr_accession",
    "transcript_accession", "protein_accession",
}


def write_chromosomes_jsonl(path: str, chromosome_data: list[dict]) -> int:
    """Stream chromosomes to NDJSON, one record per line.

    Writes the bare minimum the Ruby ingester needs (chr_accession,
    sequence_length, the per-base counts when the caller computed them, the
    sequence-report metadata columns — name, ucsc_name, genbank_accession,
    role, assembly_unit, molecule_type — when present, plus a `meta` bag for
    whatever else it produced).

    `sequence` is still carried when a caller supplies one. The Ruby side writes
    it only if the column still exists, so a caller that omits it (the reference
    pipeline, which writes a FASTA instead) is equally fine.
    """
    written = 0
    with open(path, "w", encoding="utf-8") as f:
        for raw in chromosome_data or []:
            seq = raw.get("sequence")
            seq_len = (
                raw.get("length")
                or raw.get("sequence_length")
                or (len(seq) if seq else None)
            )
            row = {
                "chr_accession":   raw["chr_accession"],
                "sequence_length": seq_len,
                "meta": {
                    k: v for k, v in raw.items()
                    if k not in _CHROMOSOME_TOP_LEVEL
                },
            }
            if seq is not None:
                row["sequence"] = seq
            for field in (*_CHROMOSOME_COUNTS, *CHROMOSOME_METADATA_COLUMNS):
                if raw.get(field) is not None:
                    row[field] = raw[field]
            f.write(json.dumps(row, ensure_ascii=False))
            f.write("\n")
            written += 1
    return written


def write_genes_jsonl(path: str, gene_data: list[dict], accession: str) -> int:
    """Stream genes to NDJSON, one record per line.

    Mirrors the historical GenePayload shape but lets every column-named field on
    the raw record flow straight into `extra` so the Ruby ingester can pick it up.
    """
    written = 0
    with open(path, "w", encoding="utf-8") as f:
        for raw in gene_data or []:
            chrom_acc = raw.get("chromosome_accession") or raw.get("chr_accession") or ""
            extra = {k: v for k, v in raw.items() if k not in KNOWN_GENE_FIELDS}
            row = {
                "gene_id":              str(raw.get("gene_id")) if raw.get("gene_id") is not None else None,
                "symbol":               raw.get("symbol"),
                "name":                 raw.get("name"),
                "gene_type":            raw.get("gene_type", "unknown"),
                "locus_tag":            raw.get("locus_tag"),
                "start":                int(raw.get("start", 0)),
                "stop":                 int(raw.get("stop", 0)),
                "orientation":          str(raw.get("orientation", "+")),
                "chromosome_accession": chrom_acc,
                "transcript_accession": raw.get("transcript_accession"),
                "protein_accession":    raw.get("protein_accession"),
                "extra":                extra,
            }
            f.write(json.dumps(row, ensure_ascii=False))
            f.write("\n")
            written += 1
    return written


def write_genome_summary_json(path: str, summary: GenomeSummaryPayload) -> None:
    """Persist the per-genome summary as a single JSON object the ingester reads.

    Whole-genome A/C/T/G aggregates are intentionally *not* written here: Ruby
    recomputes them from the freshly-loaded chromosome sequences. Gene-type
    counts (genes/protein_coding/non_coding/pseudogene/other_genes) ARE written
    — they come from NCBI's annotation stats, because the persisted Gene rows
    drop pseudogenes and most non-coding genes and would undercount.
    """
    payload = summary.model_dump()
    payload.setdefault("artifacts", {})
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, indent=2)
