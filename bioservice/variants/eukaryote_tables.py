"""Columnar tables for an other-eukaryote VCF result, and the queries its page makes.

A published result is the annotated VCF and, beside it, Parquet tables built from
that VCF with `bcftools query` and DuckDB:

    tables/variants/part_NNN.parquet     one row per normalized allele, in VCF order
    tables/transcripts/part_NNN.parquet  one row per SnpEff annotation, sorted by gene ID
    tables/calls/part_NNN.parquet        one row per sample carrying the ALT (VCFs with samples)
    tables/genes.parquet                 every annotated gene identity and its variant count

A variant's ordinal is its position in the annotated VCF. The table, the map and the
detail panel all address a variant by it. Filters are SQL over these tables, so a
saved filter is answered in well under a second rather than by rebuilding the result.
The full record (every transcript, every sample call, INFO) is read from the indexed
VCF when someone opens it, with the same `record_payload` the table rows come from.

The build streams `bcftools query` output into chunks of CHUNK_ROWS records and gives
each chunk to its own DuckDB connection. Every column is a per-record expression (a
record carries all of its annotations on one line), so no step holds more than one
chunk in memory, and the chunks run in parallel.
"""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import threading
from collections import Counter, OrderedDict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import duckdb
import pysam

from config import settings

TABLES_VERSION = 1
PAGE_SIZE = 100
CHUNK_ROWS = 500_000
IMPACTS = ("HIGH", "MODERATE", "LOW", "MODIFIER")
IMPACT_BITS = {name: 1 << index for index, name in enumerate(IMPACTS)}
# The Sequence Ontology terms SnpEff 5.4 writes (org.snpeff.snpEffect.EffectType).
# Each owns one bit of a consequence mask; a term outside the list sets OTHER_BIT and
# is kept by name in `other_terms`, so an unexpected term is still filterable exactly.
# Appending is safe; reordering is not, because each result records the list it used.
CONSEQUENCE_TERMS = (
    "3_prime_UTR_truncation", "3_prime_UTR_variant", "5_prime_UTR_premature_start_codon_gain_variant",
    "5_prime_UTR_truncation", "5_prime_UTR_variant", "TFBS_ablation", "TF_binding_site_variant",
    "bidirectional_gene_fusion", "chromosome", "chromosome_number_variation", "coding_sequence_variant",
    "conservative_inframe_deletion", "conservative_inframe_insertion", "conserved_intergenic_variant",
    "conserved_intron_variant", "custom", "disruptive_inframe_deletion", "disruptive_inframe_insertion",
    "downstream_gene_variant", "duplication", "exon_loss_variant", "exon_region", "feature_ablation",
    "feature_elongation", "feature_fusion", "frameshift_variant", "gene_fusion", "gene_variant",
    "inframe_deletion", "inframe_insertion", "initiator_codon_variant", "intergenic_region",
    "intragenic_variant", "intron_variant", "inversion", "miRNA", "missense_variant",
    "non_canonical_start_codon", "non_coding_exon_variant", "non_coding_transcript_exon_variant",
    "non_coding_transcript_variant", "protein_protein_contact", "rare_amino_acid_variant",
    "rearranged_at_DNA_level", "regulatory_region_variant", "sequence_feature", "splice_acceptor_variant",
    "splice_branch_variant", "splice_donor_variant", "splice_region_variant", "start_lost",
    "start_retained_variant", "stop_gained", "stop_lost", "stop_retained_variant",
    "structural_interaction_variant", "synonymous_variant", "transcript_ablation", "upstream_gene_variant",
)
OTHER_BIT = 63
assert len(CONSEQUENCE_TERMS) < OTHER_BIT
TABLES = ("variants", "transcripts", "calls")
# Columns a table row carries to the browser, in the shape the JSON pages had.
ROW_COLUMNS = ("ordinal", "key", "contig", "position", "end", "ref", "alt", "id", "qual", "filter",
               "gene", "impact", "consequence", "transcript", "known", "original_record")
MAP_DEFAULT_MAX = 50_000
REGION_LIMIT = 2_000
# Deeper than this, a page is found by counting matches per block of ordinals and
# then paging inside one block; ORDER BY ... OFFSET over millions of rows is not.
DIRECT_OFFSET_LIMIT = 20_000
BLOCK = 50_000


def sql_text(value: str) -> str:
    """A server-side string (a path, a fixed term) as a SQL literal. Never user input."""
    return "'" + str(value).replace("'", "''") + "'"


def sql_list(values) -> str:
    return "[" + ", ".join(sql_text(value) for value in values) + "]"


def connect(threads: int, memory: str):
    return duckdb.connect(config={"threads": threads, "memory_limit": memory,
                                  "preserve_insertion_order": False})


# ---- Build ------------------------------------------------------------------------

def _query_format(header):
    """The `bcftools query` line for this VCF and the column layout it produces."""
    known = sorted(tag for tag in header.info if tag.endswith("_RS"))
    old = "EUK_OLD" in header.info
    samples = list(header.samples)
    parts = ["%CHROM", "%POS", "%END", "%REF", "%ALT", "%ID", "%QUAL", "%FILTER",
             "%INFO/ANN" if "ANN" in header.info else "."]
    parts += [f"%INFO/{tag}" for tag in known]
    if old:
        parts.append("%INFO/EUK_OLD")
    if samples:
        # One column for every sample, items separated by spaces: a wide VCF stays one
        # field rather than three per sample.
        fields = [f"%{name}" if name in header.formats else "." for name in ("GT", "DP", "GQ")]
        parts.append("[" + ":".join(fields) + " ]")
    return "\t".join(parts) + "\n", {"known": known, "old": old, "samples": samples}


def _chunk_sql(tsv, part, out, layout, assembly, contig_lengths):
    """Statements that turn one chunk of query output into its table parts and tallies."""
    columns = {"ordinal": "BIGINT", "contig": "VARCHAR", "position": "BIGINT", "end": "BIGINT",
               "ref": "VARCHAR", "alt": "VARCHAR", "id": "VARCHAR", "qual": "VARCHAR",
               "filter": "VARCHAR", "ann": "VARCHAR"}
    for index, _ in enumerate(layout["known"]):
        columns[f"known_{index}"] = "VARCHAR"
    if layout["old"]:
        columns["old"] = "VARCHAR"
    if layout["samples"]:
        columns["calls"] = "VARCHAR"
    spec = "{" + ", ".join(f"{sql_text(name)}: {sql_text(kind)}" for name, kind in columns.items()) + "}"
    vocab = sql_list(CONSEQUENCE_TERMS)
    known = "flatten([" + ", ".join(
        f"CASE WHEN known_{i} IS NULL OR known_{i} = '.' THEN []::VARCHAR[] ELSE string_split(known_{i}, ',') END"
        for i in range(len(layout["known"]))) + "]::VARCHAR[][])"
    impact_bit = "CASE {0} " + " ".join(f"WHEN {sql_text(name)} THEN {bit}" for name, bit in IMPACT_BITS.items()) + " ELSE 0 END"
    term_mask = (f"list_reduce(list_transform({{0}}, t -> (1::UBIGINT << coalesce(list_position({vocab}, t) - 1, {OTHER_BIT})::UBIGINT)), "
                 "(a, b) -> a | b, 0::UBIGINT)")
    other = f"list_filter(list_distinct({{0}}), t -> NOT list_contains({vocab}, t))"
    lengths = "(SELECT unnest(" + sql_list(contig_lengths) + ") AS contig, unnest(" + \
              "[" + ", ".join(str(int(v)) for v in contig_lengths.values()) + "]) AS length)"
    path = lambda table: sql_text(out / table / f"part_{part:03d}.parquet")
    statements = [
        f"CREATE TABLE raw AS SELECT * FROM read_csv({sql_text(tsv)}, delim='\t', header=false, quote='', escape='', "
        f"auto_detect=false, parallel=false, columns={spec})",
        # One struct per annotation. Field order is the representative order
        # record_payload uses (impact rank, gene ID, transcript ID) with the
        # annotation's own position last, so ties keep SnpEff's order as min() does.
        f"""CREATE TABLE parsed AS SELECT * EXCLUDE (ann),
              list_transform(string_split(ann, ','), (a, i) -> struct_pack(
                rank := CASE string_split(a, '|')[3] WHEN 'HIGH' THEN 0 WHEN 'MODERATE' THEN 1
                                                   WHEN 'LOW' THEN 2 WHEN 'MODIFIER' THEN 3 ELSE 4 END,
                gene_id := coalesce(string_split(a, '|')[5], ''),
                transcript := coalesce(string_split(a, '|')[7], ''),
                seq := i,
                gene := coalesce(string_split(a, '|')[4], ''),
                impact := coalesce(string_split(a, '|')[3], ''),
                terms := string_split(coalesce(string_split(a, '|')[2], ''), '&'),
                warnings := coalesce(string_split(a, '|')[16], ''),
                fields := len(string_split(a, '|')))) AS anns,
              ann IS NULL OR ann = '.' AS unannotated
            FROM raw""",
        "DROP TABLE raw",
    ]
    # The first record SnpEff did not annotate properly, with record_payload's
    # precedence inside a record: no ANN at all, then a malformed ANN, then ERROR_.
    check = """SELECT ordinal, contig, position, unannotated,
                      list_bool_or(list_transform(anns, x -> x.fields <> 16)) AS invalid,
                      (list_filter(anns, x -> contains(x.warnings, 'ERROR_')))[1].warnings AS error
               FROM parsed
               WHERE unannotated OR list_bool_or(list_transform(anns, x -> x.fields <> 16 OR contains(x.warnings, 'ERROR_')))
               ORDER BY ordinal LIMIT 1"""
    variants = f"""COPY (
          SELECT ordinal, contig, position, "end", ref, alt,
                 nullif(id, '.') AS id, TRY_CAST(nullif(qual, '.') AS DOUBLE) AS qual,
                 CASE WHEN filter IS NULL OR filter = '.' THEN []::VARCHAR[] ELSE string_split(filter, ';') END AS filter,
                 rep.gene AS gene, rep.impact AS impact, array_to_string(rep.terms, ' & ') AS consequence,
                 rep.transcript AS transcript,
                 nullif(list_sort(list_distinct(list_filter({known}, k -> k <> ''))), []::VARCHAR[]) AS known,
                 {"nullif(old, '.')" if layout["old"] else "NULL::VARCHAR"} AS original_record,
                 list_reduce(list_transform(anns, x -> ({impact_bit.format('x.impact')})::UTINYINT), (a, b) -> a | b, 0::UTINYINT) AS impact_mask,
                 {term_mask.format('flatten(list_transform(anns, x -> x.terms))')} AS consequence_mask,
                 nullif({other.format('flatten(list_transform(anns, x -> x.terms))')}, []::VARCHAR[]) AS other_terms,
                 -- The gene identities (ID, tab, name) any annotation names, once each: a
                 -- filtered gene track counts these without joining the transcripts.
                 nullif(list_sort(list_distinct(list_transform(list_filter(anns, x -> x.gene_id <> '' OR x.gene <> ''),
                                                               x -> x.gene_id || chr(9) || x.gene))), []::VARCHAR[]) AS gene_links
          FROM (SELECT *, list_sort(anns)[1] AS rep FROM parsed)
          ORDER BY ordinal
        ) TO {path('variants')} (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 50000)"""
    transcripts = f"""COPY (
          SELECT ordinal, contig, x.gene_id AS gene_id, x.gene AS gene,
                 ({impact_bit.format('x.impact')})::UTINYINT AS impact_bit,
                 {term_mask.format('x.terms')} AS consequence_mask,
                 nullif({other.format('x.terms')}, []::VARCHAR[]) AS other_terms
          FROM (SELECT ordinal, contig, unnest(anns) AS x FROM parsed)
          ORDER BY gene_id, ordinal
        ) TO {path('transcripts')} (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)"""
    calls = None
    if layout["samples"]:
        calls = f"""COPY (
          SELECT ordinal, (sample - 1)::USMALLINT AS sample, dosage::UTINYINT AS dosage,
                 TRY_CAST(nullif(fields[2], '.') AS DOUBLE) AS depth,
                 TRY_CAST(nullif(fields[3], '.') AS DOUBLE) AS genotype_quality
          FROM (
            SELECT ordinal, sample, string_split(item, ':') AS fields,
                   len(list_filter(regexp_split_to_array(string_split(item, ':')[1], '[/|]'), a -> a = '1')) AS dosage
            FROM (SELECT ordinal, unnest(generate_series(1, len(items))) AS sample, unnest(items) AS item
                  FROM (SELECT ordinal, string_split(trim(calls), ' ') AS items FROM parsed)))
          WHERE dosage >= 1
          ORDER BY sample, ordinal
        ) TO {path('calls')} (FORMAT parquet, COMPRESSION zstd, ROW_GROUP_SIZE 100000)"""
    tallies = {
        # Per chunk, then summed: a record never spans chunks, so distinct counts add up.
        "impact": "SELECT list_sort(anns)[1].impact, count(*) FROM parsed GROUP BY ALL",
        "contig": "SELECT contig, count(*) FROM parsed GROUP BY ALL",
        "consequence": "SELECT term, count(*) FROM (SELECT DISTINCT ordinal, unnest(flatten(list_transform(anns, x -> x.terms))) AS term FROM parsed) GROUP BY ALL",
        "gene": "SELECT label, count(*) FROM (SELECT DISTINCT ordinal, coalesce(nullif(x.gene, ''), x.gene_id) AS label "
                "FROM (SELECT ordinal, unnest(anns) AS x FROM parsed)) WHERE label <> '' GROUP BY ALL",
        "hits": "SELECT contig, gene_id, gene, count(*) FROM (SELECT DISTINCT ordinal, contig, x.gene_id AS gene_id, x.gene AS gene "
                "FROM (SELECT ordinal, contig, unnest(anns) AS x FROM parsed)) WHERE gene_id <> '' OR gene <> '' GROUP BY ALL",
        "warning": "SELECT warning, count(*) FROM (SELECT DISTINCT ordinal, x.warnings AS warning "
                   "FROM (SELECT ordinal, unnest(anns) AS x FROM parsed)) WHERE warning <> '' GROUP BY ALL",
        "density": f"SELECT contig, least(99, (position - 1) * 100 // length)::INTEGER, count(*) FROM parsed JOIN {lengths} USING (contig) GROUP BY ALL",
        "rows": "SELECT count(*), min(ordinal), max(ordinal) FROM parsed",
    }
    return statements, check, variants, transcripts, calls, tallies


def _build_chunk(tsv, part, out, layout, assembly, contig_lengths):
    statements, check, variants, transcripts, calls, tallies = _chunk_sql(tsv, part, out, layout, assembly, contig_lengths)
    con = connect(settings.eukaryote_table_threads, settings.eukaryote_table_memory)
    try:
        for statement in statements:
            con.execute(statement)
        found = con.execute(check).fetchone()
        if found:
            ordinal, contig, position, unannotated, invalid, error = found
            if unannotated:
                message = f"Missing SnpEff annotation at {contig}:{position}"
            elif invalid:
                message = "SnpEff returned an invalid ANN record"
            else:
                message = f"SnpEff could not annotate a variant: {error}"
            return {"error": (ordinal, message)}
        con.execute(variants)
        con.execute(transcripts)
        if calls:
            con.execute(calls)
        return {"tallies": {name: con.execute(sql).fetchall() for name, sql in tallies.items()}}
    finally:
        con.close()
        Path(tsv).unlink(missing_ok=True)


def build_tables(vcf_path: Path, work: Path, assembly: str, contig_lengths: dict) -> dict:
    """Write tables/ under `work` from an annotated, normalized VCF. Returns the tallies the
    manifest and genome map need. Fails, as the JSON build did, on a multiallelic record,
    a repeated allele, a record SnpEff left unannotated or an ANN SnpEff marked ERROR_."""
    with pysam.VariantFile(str(vcf_path)) as vcf:
        query, layout = _query_format(vcf.header)
    out = work / "tables"
    for table in TABLES:
        if table != "calls" or layout["samples"]:
            (out / table).mkdir(parents=True, exist_ok=True)
    # Chunks are text with the whole ANN field (~0.8 KB a record): stage them on this
    # host's own work disk, not beside the result on the shared data mount.
    local = Path(settings.work_dir)
    staging = Path(tempfile.mkdtemp(prefix="eukaryote_chunks_", dir=local if local.is_dir() else work))
    workers = max(1, settings.eukaryote_table_workers or min(8, (os.cpu_count() or 2) // 2))
    futures = []
    total = 0
    log = open(work / "tables_query.log", "wb")
    process = subprocess.Popen(["bcftools", "query", "-f", query, str(vcf_path)], stdout=subprocess.PIPE, stderr=log)
    pool = ThreadPoolExecutor(max_workers=workers)
    try:
        part, rows, stream = 0, 0, None
        previous, seen = None, set()
        for line in process.stdout:
            if stream is None:
                stream = open(staging / f"part_{part:03d}.tsv", "wb")
            fields = line.split(b"\t", 5)
            if len(fields) < 6:
                raise ValueError("bcftools query returned a malformed line")
            if fields[4] == b"." or b"," in fields[4]:
                raise ValueError("Normalization left a multiallelic record")
            locus = (fields[0], fields[1])
            if locus != previous:
                previous, seen = locus, set()
            allele = (fields[3], fields[4])
            if allele in seen:
                raise ValueError("Duplicate normalized allele; combine duplicate calls before submitting")
            seen.add(allele)
            stream.write(b"%d\t" % total)
            stream.write(line)
            total += 1
            rows += 1
            if rows == CHUNK_ROWS:
                stream.close()
                futures.append(pool.submit(_build_chunk, staging / f"part_{part:03d}.tsv", part, out, layout, assembly, contig_lengths))
                part, rows, stream = part + 1, 0, None
                # Reading outpaces the chunk builds: wait rather than stage the whole file.
                waiting = [future for future in futures if not future.done()]
                if len(waiting) >= 2 * workers:
                    waiting[0].result()
        if stream is not None:
            stream.close()
            futures.append(pool.submit(_build_chunk, staging / f"part_{part:03d}.tsv", part, out, layout, assembly, contig_lengths))
        if process.wait() != 0:
            raise ValueError("tables_query failed; check the tables_query tool log")
        results = [future.result() for future in futures]
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()
        pool.shutdown(wait=True, cancel_futures=True)
        log.close()
        shutil.rmtree(staging, ignore_errors=True)
    errors = sorted(result["error"] for result in results if "error" in result)
    if errors:
        raise ValueError(errors[0][1])
    tallies = {name: Counter() for name in ("impact", "contig", "consequence", "gene", "warning")}
    hits = Counter()
    density = {}
    counted = 0
    for result in results:
        for name in tallies:
            for key, count in result["tallies"][name]:
                tallies[name][key] += count
        for contig, gene_id, gene, count in result["tallies"]["hits"]:
            hits[(contig, gene_id, gene)] += count
        for contig, bin_, count in result["tallies"]["density"]:
            density.setdefault(contig, [0] * 100)[bin_] += count
        counted += result["tallies"]["rows"][0][0]
    if counted != total:
        raise ValueError("Variant tables lost records")
    write_gene_identities(out / "genes.parquet", hits)
    parts = {table: sorted(f"tables/{table}/{path.name}" for path in (out / table).glob("*.parquet"))
             for table in TABLES if (out / table).is_dir()}
    return {"total": total, "samples": layout["samples"], "tallies": tallies, "hits": hits, "density": density,
            "tables": {"version": TABLES_VERSION, "consequence_terms": list(CONSEQUENCE_TERMS),
                       "parts": parts, "genes": "tables/genes.parquet", "page_size": PAGE_SIZE}}


def write_gene_identities(path, hits):
    con = connect(1, "512MB")
    try:
        rows = [(contig, gene_id, gene, count) for (contig, gene_id, gene), count in sorted(hits.items())]
        con.execute("CREATE TABLE g (contig VARCHAR, gene_id VARCHAR, gene VARCHAR, variants BIGINT)")
        if rows:
            con.executemany("INSERT INTO g VALUES (?, ?, ?, ?)", rows)
        con.execute(f"""COPY (SELECT contig, gene_id, gene, lower(gene_id) AS gene_id_key, lower(gene) AS gene_key, variants
                              FROM g ORDER BY gene_key, gene_id_key) TO {sql_text(path)} (FORMAT parquet, COMPRESSION zstd)""")
    finally:
        con.close()


# ---- Queries ----------------------------------------------------------------------

_CON = None
_CON_LOCK = threading.Lock()


def _cursor():
    """One DuckDB instance per process (its parquet metadata cache is shared), one
    cursor per request thread."""
    global _CON
    with _CON_LOCK:
        if _CON is None:
            _CON = duckdb.connect(config={"threads": settings.eukaryote_query_threads,
                                          "memory_limit": settings.eukaryote_query_memory,
                                          "enable_object_cache": True})
        return _CON.cursor()


class ResultTables:
    """Read-only queries over one published result. `base` is the result directory and
    `manifest` its schema-2 manifest; every file it opens is listed there."""

    def __init__(self, base: Path, manifest: dict):
        if manifest.get("schema_version") != 2 or "tables" not in manifest:
            raise LookupError("This result predates the fast result tables")
        self.base = base
        self.manifest = manifest
        # open_result replaces this with the manifest file's identity; it keys caches.
        self.version = (str(base), id(self))
        tables = manifest["tables"]
        self.terms = tables["consequence_terms"]
        self.parts = {}
        for table, names in tables["parts"].items():
            paths = [self._file(name) for name in names]
            self.parts[table] = paths
        self.genes_file = self._file(tables["genes"])
        self.samples = manifest["samples"]

    def _file(self, name):
        path = (self.base / name).resolve()
        if not path.is_relative_to(self.base.resolve()) or not path.is_file():
            raise LookupError(f"Result table is missing: {name}")
        return path

    def _source(self, table):
        paths = self.parts.get(table) or []
        if not paths:
            return None
        return "read_parquet(" + sql_list(paths) + ")"

    def _run(self, sql, params=None):
        cursor = _cursor()
        try:
            return cursor.execute(sql, params or {}).fetchall()
        finally:
            cursor.close()

    # -- filters --

    def where(self, filters: dict, impacts=None):
        """SQL over the variants table for the same predicate EukaryoteVariantSelection
        stores, and its parameters. Gene, impact and consequence must hold on one
        transcript; a sample filter needs that sample to carry the ALT."""
        clauses, params = [], {}
        if filters.get("contig"):
            clauses.append("contig = $contig")
            params["contig"] = filters["contig"]
        if filters.get("start"):
            clauses.append("position >= $start")
            params["start"] = int(filters["start"])
        if filters.get("end"):
            clauses.append("position <= $end")
            params["end"] = int(filters["end"])
        if filters.get("pass_only"):
            clauses.append("filter = ['PASS']")
        impact = filters.get("impact")
        consequence = filters.get("consequence")
        gene = filters.get("gene")
        term_clause, transcript_term = None, None
        if consequence:
            if consequence in self.terms:
                bit = 1 << self.terms.index(consequence)
                term_clause = f"consequence_mask & {bit}::UBIGINT <> 0"
            else:
                params["term"] = consequence
                term_clause = f"consequence_mask & {1 << OTHER_BIT}::UBIGINT <> 0 AND list_contains(other_terms, $term)"
            transcript_term = term_clause
        if impact:
            clauses.append(f"impact_mask & {IMPACT_BITS[impact]} <> 0")
        if term_clause:
            clauses.append(term_clause)
        if gene or (impact and consequence):
            if self._source("transcripts") is None:
                return "false", {}
            inner = []
            if gene:
                # NCBI annotations store gene IDs as "gene-<locus tag>" and Ensembl GFF3 as
                # "gene:<ID>"; readers type the bare locus tag, so it matches either form.
                identities = self._run(f"SELECT DISTINCT gene_id, gene FROM read_parquet({sql_text(self.genes_file)}) "
                                       "WHERE gene_key = lower($gene) OR gene_id_key IN "
                                       "(lower($gene), 'gene-' || lower($gene), 'gene:' || lower($gene))", {"gene": gene})
                if not identities:
                    return "false", {}
                params["gene_ids"] = sorted({row[0] for row in identities})
                params["gene_pairs"] = [f"{gene_id}\t{name}" for gene_id, name in identities]
                # The ID list lets the scan skip row groups (the table is sorted by gene
                # ID); the pair list keeps a name match from widening to every gene that
                # shares the ID under another name.
                inner.append("gene_id IN (SELECT unnest($gene_ids)) AND list_contains($gene_pairs, gene_id || chr(9) || gene)")
            if impact:
                inner.append(f"impact_bit = {IMPACT_BITS[impact]}")
            if transcript_term:
                inner.append(transcript_term)
            clauses.append(f"ordinal IN (SELECT ordinal FROM {self._source('transcripts')} WHERE {' AND '.join(inner)})")
        if filters.get("sample"):
            if filters["sample"] not in self.samples:
                raise ValueError("Unknown sample filter")
            source = self._source("calls")
            if source is None:
                return "false", {}
            sample = [f"sample = {self.samples.index(filters['sample'])}"]
            if filters.get("min_depth") is not None:
                sample.append("depth IS NOT NULL AND depth >= $min_depth")
                params["min_depth"] = filters["min_depth"]
            if filters.get("min_gq") is not None:
                sample.append("genotype_quality IS NOT NULL AND genotype_quality >= $min_gq")
                params["min_gq"] = filters["min_gq"]
            clauses.append(f"ordinal IN (SELECT ordinal FROM {source} WHERE {' AND '.join(sample)})")
        # The representative impact: the map's colour and the legend's tiers. Both
        # the saved filter's list and the map's own may apply; a variant must pass each.
        for name, shown in (("shown_impacts", filters.get("impacts")), ("impacts", impacts)):
            if shown is None:
                continue
            if not shown:
                return "false", {}
            clauses.append(f"impact IN (SELECT unnest(${name}))")
            params[name] = list(shown)
        return (" AND ".join(clauses) or "true"), params

    # -- table --

    def summary(self, filters):
        """Totals and counts for the filtered set. One pass groups the matching variants
        by (impact, contig, consequence mask), a few thousand groups even for millions of
        variants; the per-term counts are summed from the masks here."""
        empty = {"total": 0, "pages": 0, "counts": {"impact": {}, "consequence": {}, "contig": {}}}
        variants = self._source("variants")
        if variants is None:
            return empty
        where, params = self.where(filters)
        impact, contig, by_bit, total = Counter(), Counter(), Counter(), 0
        for impact_name, contig_name, mask, count in self._run(
                f"SELECT impact, contig, consequence_mask, count(*) FROM {variants} WHERE {where} GROUP BY ALL", params):
            total += count
            impact[impact_name] += count
            contig[contig_name] += count
            bit = 0
            while mask:
                if mask & 1:
                    by_bit[bit] += count
                mask >>= 1
                bit += 1
        if not total:
            return empty
        consequence = {self.terms[bit]: count for bit, count in by_bit.items() if bit < len(self.terms)}
        if by_bit.get(OTHER_BIT):
            for term, count in self._run(f"SELECT term, count(*) FROM (SELECT DISTINCT ordinal, unnest(other_terms) AS term "
                                         f"FROM {variants} WHERE other_terms IS NOT NULL AND {where}) GROUP BY ALL", params):
                consequence[term] = count
        return {"total": total, "pages": -(-total // PAGE_SIZE),
                "counts": {"impact": dict(impact), "consequence": consequence, "contig": dict(contig)}}

    def _ordinals(self, where, params, page):
        """The ordinals on one page of the filtered set, in order."""
        variants = self._source("variants")
        offset = page * PAGE_SIZE
        if where == "true":
            return list(range(offset, min(offset + PAGE_SIZE, self.manifest["total"])))
        if offset <= DIRECT_OFFSET_LIMIT:
            rows = self._run(f"SELECT ordinal FROM {variants} WHERE {where} ORDER BY ordinal LIMIT {PAGE_SIZE} OFFSET {offset}", params)
            return [row[0] for row in rows]
        seen = 0
        for block, count in self._run(f"SELECT ordinal // {BLOCK} AS block, count(*) FROM {variants} WHERE {where} "
                                      "GROUP BY block ORDER BY block", params):
            if seen + count > offset:
                rows = self._run(f"SELECT ordinal FROM {variants} WHERE ordinal >= {block * BLOCK} AND {where} "
                                 f"ORDER BY ordinal LIMIT {PAGE_SIZE} OFFSET {offset - seen}", params)
                return [row[0] for row in rows]
            seen += count
        return []

    def rows(self, filters, page):
        if page < 0:
            raise ValueError("Page is out of range")
        if self._source("variants") is None:
            if page:
                raise ValueError("Page is out of range")
            return []
        where, params = self.where(filters)
        ordinals = self._ordinals(where, params, page)
        if not ordinals:
            if page:
                raise ValueError("Page is out of range")
            return []
        return self._fetch(ordinals)

    def _fetch(self, ordinals):
        # The row key is record_payload's: a hash of assembly and allele. It is computed
        # for the rows asked for rather than stored (it would be most of the table).
        columns = ", ".join("sha256($assembly || ':' || contig || ':' || position::VARCHAR || ':' || ref || ':' || alt)"
                            if name == "key" else f'"{name}"' for name in ROW_COLUMNS)
        rows = self._run(f"SELECT {columns} FROM {self._source('variants')} WHERE ordinal BETWEEN $low AND $high "
                         "AND list_contains($ordinals, ordinal) ORDER BY ordinal",
                         {"low": min(ordinals), "high": max(ordinals), "ordinals": list(ordinals),
                          "assembly": self.manifest["reference"].get("assembly_accession", "")})
        return [dict(zip(ROW_COLUMNS, row)) for row in rows]

    def position(self, filters, ordinal):
        """Where one variant sits in the filtered table: its page and its 1-based
        place in the whole list, or None for both outside it."""
        where, params = self.where(filters)
        variants = self._source("variants")
        if variants is None:
            return {"ordinal": ordinal, "page": None, "place": None}
        params = {**params, "ordinal": int(ordinal)}
        hit = self._run(f"SELECT count(*) FROM {variants} WHERE ordinal = $ordinal AND {where}", params)[0][0]
        if not hit:
            return {"ordinal": ordinal, "page": None, "place": None}
        before = self._run(f"SELECT count(*) FROM {variants} WHERE ordinal < $ordinal AND {where}", params)[0][0]
        return {"ordinal": ordinal, "page": before // PAGE_SIZE, "place": before + 1}

    def density(self, filters):
        """100 bins per represented contig, each contig on its own scale (the table's density)."""
        where, params = self.where(filters)
        variants = self._source("variants")
        if variants is None:
            return {}
        lengths = self.manifest["reference"]["contigs"]
        params = {**params, "names": list(lengths), "lengths": [int(v) for v in lengths.values()]}
        density = {}
        for contig, bin_, count in self._run(
                f"SELECT contig, least(99, (position - 1) * 100 // length)::INTEGER, count(*) FROM {variants} "
                "JOIN (SELECT unnest($names) AS contig, unnest($lengths) AS length) USING (contig) "
                f"WHERE {where} GROUP BY ALL", params):
            density.setdefault(contig, [0] * 100)[bin_] += count
        return density

    # -- map --

    def map_rows(self, filters, windows, limit, impacts=None):
        """Variants whose span touches one of `windows` ({contig: (first, last)} or None
        for everything), in VCF order, at most `limit`, and whether more existed."""
        where, params = self.where(filters, impacts)
        variants = self._source("variants")
        if variants is None or windows == {}:
            return [], False
        if windows is not None:
            spans = []
            for index, (contig, (first, last)) in enumerate(windows.items()):
                spans.append(f"(contig = $c{index} AND \"end\" >= $f{index} AND position <= $l{index})")
                params.update({f"c{index}": contig, f"f{index}": int(first), f"l{index}": int(last)})
            where = f"({' OR '.join(spans)}) AND {where}"
        # Matches are counted per block of ordinals first, so the ordered read stops at
        # the block holding the limit-th match instead of sorting every match.
        bound, seen = None, 0
        for block, count in self._run(f"SELECT ordinal // {BLOCK} AS block, count(*) FROM {variants} WHERE {where} "
                                      "GROUP BY block ORDER BY block", params):
            seen += count
            if seen > limit:
                bound = (block + 1) * BLOCK
                break
        scope = f"ordinal < {bound} AND {where}" if bound is not None else where
        rows = self._run(f"SELECT ordinal, contig, position, \"end\", ref, alt, impact, gene, consequence FROM {variants} "
                         f"WHERE {scope} ORDER BY ordinal LIMIT {int(limit) + 1}", params)
        keys = ("ordinal", "contig", "position", "end", "ref", "alt", "impact", "gene", "consequence")
        return [dict(zip(keys, row)) for row in rows[:limit]], len(rows) > limit

    def map_density(self, filters, bin_size, impacts=None):
        where, params = self.where(filters, impacts)
        variants = self._source("variants")
        bins = {}
        if variants is None:
            return bins
        for contig, bin_, count in self._run(f"SELECT contig, (position - 1) // {int(bin_size)}, count(*) FROM {variants} "
                                             f"WHERE {where} GROUP BY ALL", params):
            bins.setdefault(contig, {})[int(bin_)] = count
        return bins

    def gene_hits(self, filters):
        """(contig, gene ID, gene name) -> variants for the filtered set, counted per
        variant across all of its annotations, as the genome map's gene track counts."""
        variants = self._source("variants")
        if variants is None:
            return Counter()
        if not filters:
            rows = self._run(f"SELECT contig, gene_id, gene, variants FROM read_parquet({sql_text(self.genes_file)})")
            return Counter({(contig, gene_id, gene): count for contig, gene_id, gene, count in rows})
        where, params = self.where(filters)
        hits = Counter()
        for contig, link, count in self._run(f"SELECT contig, link, count(*) FROM (SELECT contig, unnest(gene_links) AS link "
                                             f"FROM {variants} WHERE gene_links IS NOT NULL AND {where}) GROUP BY ALL", params):
            gene_id, _, gene = link.partition("\t")
            hits[(contig, gene_id, gene)] += count
        return hits

    def locate(self, ordinal):
        variants = self._source("variants")
        if variants is None:
            return None
        rows = self._run(f"SELECT contig, position, ref, alt FROM {variants} WHERE ordinal = $ordinal", {"ordinal": int(ordinal)})
        return rows[0] if rows else None

    def selected_ordinals(self, filters):
        where, params = self.where(filters)
        if self._source("variants") is None:
            return []
        return [row[0] for row in self._run(f"SELECT ordinal FROM {self._source('variants')} WHERE {where} ORDER BY ordinal", params)]


_LOADED = OrderedDict()
_LOADED_LOCK = threading.Lock()


def open_result(manifest_path: Path) -> ResultTables:
    """A ResultTables for this manifest, reused while the manifest file is unchanged."""
    stat = manifest_path.stat()
    key = (str(manifest_path), stat.st_mtime_ns, stat.st_size)
    with _LOADED_LOCK:
        if key in _LOADED:
            _LOADED.move_to_end(key)
            return _LOADED[key]
    with open(manifest_path) as stream:
        manifest = json.load(stream)
    tables = ResultTables(manifest_path.parent, manifest)
    tables.version = key
    with _LOADED_LOCK:
        _LOADED[key] = tables
        while len(_LOADED) > 32:
            _LOADED.popitem(last=False)
    return tables
