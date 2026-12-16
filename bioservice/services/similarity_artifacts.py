"""Versioned protein-similarity artifacts. SQLite is a disposable file index,
not application state; no connection to Rails' PostgreSQL is made here.

The overview is precomputed JSON. Only bounded result pages and one alignment
at a time are decoded from the index. Old generations remain readable while a
new manifest is atomically published.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import sqlite3
import time
import uuid
from collections import Counter

SCHEMA_VERSION = 2
MAX_PAGE = 500
REQUIRED = {"query", "target", "pident", "alnlen", "qstart", "qend", "tstart", "tend", "evalue", "raw"}


def compact(value):
    return json.dumps(value, separators=(",", ":"), allow_nan=False)


def protein_catalog(gff_path, contigs, fasta_path=None):
    """Use assembly-local transcript coordinates and exact versioned proteins."""
    from services.GFF3GeneStructures import iter_gene_structures
    lengths = {}
    if fasta_path and Path(fasta_path).is_file():
        from Bio import SeqIO
        lengths = {r.id: len(r.seq) for r in SeqIO.parse(str(fasta_path), "fasta")}
    records = {}
    for tx, _ in iter_gene_structures(str(gff_path), valid_seqids=[c["id"] for c in contigs]):
        accession = tx.get("protein_accession")
        if not accession or not tx.get("cds") or tx.get("pseudo"):
            continue
        record = {
            "accession": accession, "gene_id": str(tx.get("ncbi_gene_id") or tx["gene_gff_id"]),
            "symbol": tx.get("gene_symbol") or tx.get("locus_tag") or accession,
            "product": tx.get("product"), "contig": tx["chromosome_accession"],
            "start": tx["start"], "stop": tx["stop"],
            "strand": -1 if tx["orientation"] == "minus" else 1,
            "length": lengths.get(accession), "representative": tx["is_representative"],
        }
        previous = records.get(accession)
        if previous and (previous["gene_id"], previous["contig"]) != (record["gene_id"], record["contig"]):
            previous["ambiguous"] = True
            continue
        if previous is None or (record["representative"] and not previous.get("ambiguous")):
            records[accession] = record
    if not records:
        raise ValueError("No mapped coding proteins in reference annotation")
    return records


def number(row, field, optional=False, integer=False):
    raw = row.get(field)
    if raw in (None, "") and optional:
        return None
    value = float(raw)
    if not math.isfinite(value) or value < 0 or (integer and not value.is_integer()):
        raise ValueError(f"Invalid {field}: {raw!r}")
    return int(value) if integer else value


def build(tsv_path, proteins, contigs, accession, provenance=None):
    tsv = Path(tsv_path)
    if not tsv.is_file() or not tsv.stat().st_size:
        raise ValueError("Similarity TSV is missing or empty")
    if not proteins:
        raise ValueError("Protein coordinate catalog is empty")
    valid_contigs = {c["id"]: c for c in contigs}
    for key, protein in proteins.items():
        if protein["contig"] not in valid_contigs or not (1 <= protein["start"] <= protein["stop"] <= valid_contigs[protein["contig"]]["length"]):
            raise ValueError(f"Invalid genomic coordinates for {key}")
    root = tsv.parent / "similarity"
    root.mkdir(exist_ok=True)
    version = uuid.uuid4().hex
    stage = root / f".building-{version}"
    stage.mkdir()
    counts = Counter()
    counts["ambiguous_proteins"] = sum(bool(p.get("ambiguous")) for p in proteins.values())
    source_stat = tsv.stat()
    db = sqlite3.connect(stage / "hits.sqlite")
    try:
        db.executescript("""
            PRAGMA journal_mode=OFF; PRAGMA synchronous=OFF; PRAGMA temp_store=FILE;
            CREATE TABLE hits (
                id INTEGER PRIMARY KEY, pair TEXT UNIQUE, q TEXT, t TEXT,
                qc TEXT, tc TEXT, qs INTEGER, qe INTEGER, ts INTEGER, te INTEGER,
                identity REAL, coverage REAL, evalue REAL, score REAL,
                data TEXT NOT NULL, alignment TEXT,
                qg TEXT, tg TEXT, closest INTEGER NOT NULL DEFAULT 0
            );
            CREATE TABLE proteins (accession TEXT PRIMARY KEY, symbol TEXT, gene_id TEXT, data TEXT);
        """)
        db.executemany("INSERT INTO proteins VALUES (?,?,?,?)", (
            (key, p["symbol"], p["gene_id"], compact(p)) for key, p in proteins.items()))
        digest = hashlib.sha256()
        with tsv.open() as stream:
            def lines():
                for line in stream:
                    digest.update(line.encode())
                    yield line
            reader = csv.DictReader(lines(), delimiter="\t")
            if not REQUIRED.issubset(reader.fieldnames or []):
                raise ValueError("Similarity TSV has missing column headers")
            for row in reader:
                counts["source_rows"] += 1
                try:
                    identity = number(row, "pident")
                    if identity > 100:
                        raise ValueError("Identity exceeds 100")
                    values = {k: number(row, k, integer=True) for k in ("alnlen", "qstart", "qend", "tstart", "tend")}
                    if min(values.values()) < 1:
                        raise ValueError("Alignment coordinates and length must be positive")
                    evalue, score = number(row, "evalue"), number(row, "raw")
                    q, t = row["query"], row["target"]
                    if q == t:
                        counts["self_matches"] += 1
                        continue
                    if q not in proteins or t not in proteins:
                        counts["unmapped_rows"] += 1
                        continue
                    qp, tp = proteins[q], proteins[t]
                    if qp.get("ambiguous") or tp.get("ambiguous"):
                        counts["ambiguous_rows"] += 1
                        continue
                    if qp["gene_id"] == tp["gene_id"]:
                        counts["same_gene_rows"] += 1
                        continue
                    # Exclude overlapping genomic spans to avoid readthrough-dominated
                    # views. Span overlap alone does not establish exon sharing
                    # or classify the biological relationship.
                    if qp["contig"] == tp["contig"] and qp["start"] <= tp["stop"] and tp["start"] <= qp["stop"]:
                        counts["overlapping_loci_rows"] += 1
                        continue
                    qlen = number(row, "qlen", optional=True, integer=True) or qp.get("length")
                    tlen = number(row, "tlen", optional=True, integer=True) or tp.get("length")
                    qcov = number(row, "qcov", optional=True)
                    tcov = number(row, "tcov", optional=True)
                    qcov = qcov * 100 if qcov is not None else ((values["qend"] - values["qstart"] + 1) * 100 / qlen if qlen else None)
                    tcov = tcov * 100 if tcov is not None else ((values["tend"] - values["tstart"] + 1) * 100 / tlen if tlen else None)
                    if any(v is not None and not 0 <= v <= 100.01 for v in (qcov, tcov)):
                        raise ValueError("Coverage outside 0–100%")
                    qaln, taln = row.get("qaln"), row.get("taln")
                    if bool(qaln) != bool(taln) or (qaln and len(qaln) != len(taln)):
                        raise ValueError("Inconsistent aligned sequences")
                    if q > t:
                        q, t, qp, tp, qlen, tlen, qcov, tcov, qaln, taln = t, q, tp, qp, tlen, qlen, tcov, qcov, taln, qaln
                        values["qstart"], values["tstart"] = values["tstart"], values["qstart"]
                        values["qend"], values["tend"] = values["tend"], values["qend"]
                    if values["qend"] < values["qstart"] or values["tend"] < values["tstart"]:
                        raise ValueError("Protein alignment coordinates are reversed")
                    if (qlen and values["qend"] > qlen) or (tlen and values["tend"] > tlen):
                        raise ValueError("Alignment exceeds protein length")
                    record = {
                        "query": {**qp, "length": qlen}, "target": {**tp, "length": tlen},
                        "identity": identity, "query_coverage": qcov, "target_coverage": tcov,
                        "evalue": evalue, "raw_score": score, "bit_score": number(row, "bits", optional=True),
                        "mismatches": number(row, "mismatch", optional=True, integer=True),
                        "gap_opens": number(row, "gapopen", optional=True, integer=True),
                        "has_alignment": bool(qaln), **values,
                    }
                    coverage = min(qcov, tcov) if qcov is not None and tcov is not None else None
                    db.execute("""INSERT INTO hits(pair,q,t,qc,tc,qs,qe,ts,te,identity,coverage,evalue,score,data,alignment,qg,tg)
                        VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?) ON CONFLICT(pair) DO UPDATE SET
                        identity=excluded.identity,coverage=excluded.coverage,evalue=excluded.evalue,
                        score=excluded.score,data=excluded.data,alignment=excluded.alignment
                        WHERE excluded.score > hits.score OR
                        (excluded.score = hits.score AND excluded.identity > hits.identity)""",
                        (q + "|" + t, q, t, qp["contig"], tp["contig"], qp["start"], qp["stop"], tp["start"], tp["stop"],
                         identity, coverage, evalue, score, compact(record), compact({"query": qaln, "target": taln}) if qaln else None,
                         qp["gene_id"], tp["gene_id"]))
                    counts["mapped_rows"] += 1
                except (ValueError, TypeError, KeyError) as error:
                    raise ValueError(f"Malformed similarity row {reader.line_num}: {error}") from error
        if counts["source_rows"] and not counts["mapped_rows"] and (counts["unmapped_rows"] or counts["ambiguous_rows"]):
            raise ValueError("No similarity matches map to this assembly's protein catalog")
        if (source_stat.st_size, source_stat.st_mtime_ns) != (tsv.stat().st_size, tsv.stat().st_mtime_ns):
            raise ValueError("Similarity TSV changed during indexing")
        # Each gene's closest relative: its highest-scoring match (then the
        # higher identity). One link per gene keeps a family of n copies to
        # about n links on the map instead of n*(n-1)/2.
        db.execute("""UPDATE hits SET closest=1 WHERE id IN (
            SELECT id FROM (
                SELECT id, row_number() OVER (PARTITION BY gene ORDER BY score DESC, identity DESC, id) AS rank
                FROM (SELECT id, qg AS gene, score, identity FROM hits
                      UNION ALL SELECT id, tg, score, identity FROM hits))
            WHERE rank=1)""")
        db.executescript("""
            CREATE INDEX hits_rank ON hits(identity DESC,score DESC,id);
            CREATE INDEX hits_closest_rank ON hits(identity DESC,score DESC,id) WHERE closest=1;
            CREATE INDEX hits_closest_qc ON hits(qc,identity DESC,score DESC,id) WHERE closest=1;
            CREATE INDEX hits_closest_tc ON hits(tc,identity DESC,score DESC,id) WHERE closest=1;
            CREATE INDEX hits_closest_pair ON hits(qc,tc,identity DESC,score DESC,id) WHERE closest=1;
            CREATE INDEX hits_qc ON hits(qc,identity DESC,score DESC,id);
            CREATE INDEX hits_tc ON hits(tc,identity DESC,score DESC,id);
            CREATE INDEX hits_pair ON hits(qc,tc,identity DESC,score DESC,id);
            CREATE INDEX hits_q ON hits(q); CREATE INDEX hits_t ON hits(t);
            CREATE INDEX proteins_symbol ON proteins(symbol COLLATE NOCASE);
        """)
        counts["unique_pairs"] = db.execute("SELECT count(*) FROM hits").fetchone()[0]
        counts["duplicate_rows"] = counts["mapped_rows"] - counts["unique_pairs"]
        counts["proteins_with_hits"] = db.execute("SELECT count(*) FROM (SELECT q FROM hits UNION SELECT t FROM hits)").fetchone()[0]
        counts["pairs_with_alignment"] = db.execute("SELECT count(*) FROM hits WHERE alignment IS NOT NULL").fetchone()[0]
        counts["pairs_with_coverage"] = db.execute("SELECT count(*) FROM hits WHERE coverage IS NOT NULL").fetchone()[0]
        counts["closest_pairs"] = db.execute("SELECT count(*) FROM hits WHERE closest=1").fetchone()[0]
        pairs = []
        for a, b, n, closest, high, medium, low in db.execute("""SELECT min(qc,tc),max(qc,tc),count(*),sum(closest),
            sum(identity>=90),sum(identity>=70 AND identity<90),sum(identity>=50 AND identity<70)
            FROM hits GROUP BY min(qc,tc),max(qc,tc)"""):
            pairs.append({"query": a, "target": b, "count": n, "closest": closest, "high": high, "medium": medium, "low": low, "distant": n-high-medium-low})
        overview = {
            "schema_version": SCHEMA_VERSION, "version": version, "accession": accession,
            "built_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "source": {"sha256": digest.hexdigest(), "bytes": source_stat.st_size, "mtime_ns": source_stat.st_mtime_ns},
            "provenance": provenance or {"engine": "MMseqs2", "identity_method": "legacy/unknown", "protein_selection": "legacy"},
            "counts": dict(counts), "contigs": contigs, "pairs": pairs,
            "page_limit": MAX_PAGE, "coordinate_system": "1-based inclusive; protein alignment in amino acids",
        }
        db.execute("ANALYZE")
        db.commit()
        (stage / "overview.json").write_text(compact(overview))
        db.close()
        stage.rename(root / version)
        pointer = root / f".manifest-{version}.json"
        pointer.write_text(compact(overview))
        os.replace(pointer, root / "manifest.json")
        return overview
    except Exception:
        db.close()
        shutil.rmtree(stage, ignore_errors=True)
        raise


def query(tsv_path, *, version=None, chromosome=None, target=None, identity=0, coverage=0,
          max_evalue=None, gene=None, start=None, stop=None, offset=0, limit=100, hit_id=None, closest=False):
    root = Path(tsv_path).parent / "similarity"
    overview = json.loads((root / "manifest.json").read_text())
    if overview.get("schema_version") != SCHEMA_VERSION:
        raise ValueError("Unsupported similarity artifact version")
    if version and version != overview["version"]:
        raise ValueError("Similarity data was rebuilt; reload the overview")
    version = overview["version"]
    if len(version) != 32 or any(c not in "0123456789abcdef" for c in version):
        raise ValueError("Invalid similarity artifact generation")
    db = sqlite3.connect(f"file:{root / version / 'hits.sqlite'}?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    # Bound pathological queries as well as response size. This is a read-only
    # artifact: cancellation cannot leave application records half-written.
    deadline = time.monotonic() + 8
    db.set_progress_handler(lambda: int(time.monotonic() > deadline), 10000)
    try:
        if hit_id is not None:
            row = db.execute("SELECT id,data,alignment FROM hits WHERE id=?", (hit_id,)).fetchone()
            if row is None:
                raise FileNotFoundError("Similarity match not found")
            return {"version": version, "hit": {"id": row["id"], **json.loads(row["data"]), "alignment": json.loads(row["alignment"]) if row["alignment"] else None}}
        clauses, args = ["identity>=?"], [identity]
        if closest:
            clauses.append("closest=1")  # literal, so the partial indexes apply
        contig_ids = {c["id"] for c in overview["contigs"]}
        if chromosome:
            if chromosome not in contig_ids or (target and target not in contig_ids):
                raise ValueError("Unknown chromosome")
            if target:
                clauses.append("((qc=? AND tc=?) OR (qc=? AND tc=?))")
                args.extend([chromosome, target, target, chromosome])
            else:
                clauses.append("(qc=? OR tc=?)")
                args.extend([chromosome, chromosome])
            if start is not None and stop is not None:
                clauses.append("((qc=? AND qs<=? AND qe>=?) OR (tc=? AND ts<=? AND te>=?))")
                args.extend([chromosome, stop, start, chromosome, stop, start])
        elif target or start is not None or stop is not None:
            raise ValueError("A chromosome is required for target/window filters")
        if coverage:
            clauses.append("coverage>=?")
            args.append(coverage)
        if max_evalue is not None:
            clauses.append("evalue<=?")
            args.append(max_evalue)
        if gene:
            # Exact accessions, GeneIDs and case-insensitive symbols; never a
            # wildcard scan through millions of duplicated annotation strings.
            clauses.append("(q IN (SELECT accession FROM proteins WHERE accession=? OR gene_id=? OR symbol=? COLLATE NOCASE) OR t IN (SELECT accession FROM proteins WHERE accession=? OR gene_id=? OR symbol=? COLLATE NOCASE))")
            args.extend([gene] * 6)
        where = " AND ".join(clauses)
        total = db.execute("SELECT count(*) FROM hits WHERE " + where, args).fetchone()[0]
        rows = db.execute("SELECT id,data FROM hits WHERE " + where + " ORDER BY identity DESC,score DESC,id LIMIT ? OFFSET ?", [*args, min(limit, MAX_PAGE), offset])
        hits = [{"id": row["id"], "version": version, **json.loads(row["data"])} for row in rows]
        return {"version": version, "total": total, "offset": offset, "limit": min(limit, MAX_PAGE),
                "has_more": offset + len(hits) < total, "hits": hits}
    finally:
        db.close()
