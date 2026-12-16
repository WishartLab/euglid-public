#!/usr/bin/env python
"""Find `genomes` rows whose NCBI accession is no longer current, and resolve
each one to the accession that replaces it.

Why this exists
---------------
`genomes.accession_number` was populated once, at ingest. NCBI retires
assemblies continuously, so a stored accession rots in one of two very
different ways — and the distinction matters, because the NCBI Datasets CLI
reports them differently:

1. **Superseded version** (``assembly_status: "previous"``).
   The assembly lineage is alive; only the version suffix moved. Datasets
   reports this by returning a record whose ``current_accession`` differs from
   the ``accession`` you asked for::

       GCF_000001405.26  ->  current_accession GCF_000001405.40

   The replacement is stated outright. Nothing else needs to be looked up.

2. **Suppressed** (``assembly_status: "suppressed"``).
   NCBI withdrew the assembly and has no successor *inside that lineage*, so
   ``current_accession`` is echoed back **unchanged** — it points at the dead
   accession itself. This is the trap: reading `current_accession` alone makes
   a suppressed record look healthy. The pig in this database is exactly this
   case::

       GCF_000003025.6 (Sscrofa11.1)  status=suppressed
       current_accession              GCF_000003025.6   <- same, and useless
       datasets summary genome taxon 9823 --reference
                                      GCF_054392235.1   <- the actual successor

   The replacement only exists via a *taxon* lookup, and it is a different
   assembly with different coordinates, not a version bump.

So the rule this script encodes is: **trust `current_accession` only when it
actually differs; otherwise trust `assembly_status`, and fall back to a taxon
lookup.**

What it does NOT do
-------------------
It never writes to PostgreSQL. `bioservice/environment.yaml` deliberately ships
no Postgres driver so that every write stays in ActiveRecord, and this script
honours that: it reads (via a read-only `psql` query, or a plain accession
file) and emits a reviewable plan. Apply the plan with::

    bin/rails 'genomes:apply_accession_plan[tmp/accession_plan.json]'

Usage
-----
    conda run -n euglid python bioservice/scripts/update_reference_accessions.py \
        --from-db --out tmp/accession_plan.json --tsv tmp/accession_plan.tsv

    # or offline, against a plain list of accessions (one per line)
    ... --accessions-file accs.txt

    # only look at specific rows
    ... --accession GCF_000003025.6 --accession GCF_000001405.26
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

DATASETS_BIN = os.getenv("DATASETS_BIN", "datasets")
NCBI_API_KEY = os.getenv("NCBI_API_KEY", "")

# `datasets summary genome accession --inputfile` handled all 1,429 accessions
# in a single ~3 s call, but chunking keeps one transient network error from
# costing the whole run and keeps the retry unit small.
CHUNK_SIZE = 500

# Assembly levels, best first — used only to rank tier-4 fallback candidates.
LEVEL_RANK = {"Complete Genome": 0, "Chromosome": 1, "Scaffold": 2, "Contig": 3}
CATEGORY_RANK = {"reference genome": 0, "representative genome": 1}

ACCESSION_RE = re.compile(r"^GC[AF]_\d{9}\.\d+$")


# ---------------------------------------------------------------------------
# datasets CLI plumbing
# ---------------------------------------------------------------------------
def _api_key_flags() -> list[str]:
    """The API key raises the NCBI rate limit. Never pass the placeholder."""
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        return ["--api-key", NCBI_API_KEY]
    return []


def run_datasets(args: list[str], *, timeout: int = 180) -> list[dict]:
    """Run a `datasets summary ...` command and parse its JSON Lines stdout.

    Two behaviours of the CLI are load-bearing here:

    * The "New version of client ... available" notice goes to **stderr**, so
      stdout is clean JSON Lines and needs no filtering.
    * Querying an accession NCBI does not know is **not** an error: the process
      exits 0 and simply omits that record. Callers must therefore reconcile
      what they asked for against what came back, rather than trusting the exit
      code. `summarize_accessions` does exactly that.
    """
    cmd = [DATASETS_BIN, "summary", "genome", *args, "--as-json-lines", *_api_key_flags()]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        raise TimeoutError(f"datasets timed out after {timeout}s: {' '.join(args)}")

    if proc.returncode != 0:
        err = (proc.stderr or "").strip()
        # An empty result set for a taxon filter is reported as a non-zero exit
        # with an explanatory message; that is a legitimate "no match", not a
        # failure, and the tiered fallback below depends on seeing it as such.
        if "No genome" in err or "no genome" in err or not err:
            return []
        raise RuntimeError(f"datasets failed ({proc.returncode}): {err}")

    records = []
    for line in proc.stdout.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            records.append(json.loads(line))
        except json.JSONDecodeError:
            continue
    return records


def summarize_accessions(accessions: list[str], *, retries: int = 2) -> dict[str, dict]:
    """Return {accession: summary record} for every accession NCBI recognises.

    Accessions NCBI has never heard of are absent from the result — that
    absence is the signal for the `not_in_ncbi` classification.
    """
    found: dict[str, dict] = {}
    for start in range(0, len(accessions), CHUNK_SIZE):
        chunk = accessions[start:start + CHUNK_SIZE]
        # --inputfile avoids an argv length limit at a few thousand accessions.
        tmp = Path(f".datasets_chunk_{os.getpid()}_{start}.txt")
        tmp.write_text("\n".join(chunk) + "\n")
        try:
            for attempt in range(retries + 1):
                try:
                    for rec in run_datasets(["accession", "--inputfile", str(tmp)]):
                        if rec.get("accession"):
                            found[rec["accession"]] = rec
                    break
                except (TimeoutError, RuntimeError) as exc:
                    if attempt == retries:
                        raise
                    print(f"  ! {exc} — retrying ({attempt + 1}/{retries})", file=sys.stderr)
                    time.sleep(2 * (attempt + 1))
        finally:
            tmp.unlink(missing_ok=True)
        print(f"  queried {min(start + CHUNK_SIZE, len(accessions))}/{len(accessions)}",
              file=sys.stderr)
    return found


# ---------------------------------------------------------------------------
# Taxon fallback — only needed when current_accession is a dead end
# ---------------------------------------------------------------------------
def _species_taxid(taxid: int) -> int | None:
    """Roll a sub-species taxon up to its species via `summary taxonomy`.

    Needed for rows like *Gasterosteus aculeatus aculeatus* (481459), whose own
    taxon has no live RefSeq genome at all while the parent species (69293)
    carries the current reference.
    """
    cmd = [DATASETS_BIN, "summary", "taxonomy", "taxon", str(taxid),
           "--as-json-lines", *_api_key_flags()]
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    except subprocess.TimeoutExpired:
        return None
    if proc.returncode != 0:
        return None
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        try:
            node = json.loads(line)
        except json.JSONDecodeError:
            continue
        species = (node.get("taxonomy", {})
                       .get("classification", {})
                       .get("species", {}))
        sid = species.get("id")
        if sid and sid != taxid:
            return sid
    return None


def _rank_candidate(rec: dict) -> tuple:
    """Sort key for tier-4 candidates: best assembly first.

    Preference order — designated reference/representative, then annotated
    (this project needs GFF3 exon/intron structure, so an unannotated assembly
    is close to useless), then assembly level, then contiguity, then recency.
    """
    info = rec.get("assembly_info", {})
    stats = rec.get("assembly_stats", {})
    try:
        n50 = int(stats.get("contig_n50") or 0)
    except (TypeError, ValueError):
        n50 = 0
    return (
        CATEGORY_RANK.get(info.get("refseq_category"), 9),
        0 if rec.get("annotation_info") else 1,
        LEVEL_RANK.get(info.get("assembly_level"), 9),
        -n50,
        # release_date sorts lexicographically as ISO-8601; newer first.
        info.get("release_date") or "",
    )


def resolve_by_taxon(taxid: int | None, organism: str | None) -> tuple[dict | None, str]:
    """Find the assembly that should replace a dead accession.

    Returns (record, tier). Tried in order — measured against the 70 distinct
    suppressed taxa in this database, tiers 1-3 resolved every one:

      1. exact taxon, reference genome only   (68/70)
      2. taxon including sub-species          (1/70)
      3. sub-species rolled up to species     (1/70)
      4. best-ranked annotated RefSeq genome  (last resort)
    """
    key = str(taxid) if taxid else (organism or "")
    if not key:
        return None, "no_taxon"

    for args, tier in (
        ([key, "--reference", "--tax-exact-match"], "taxon_reference_exact"),
        ([key, "--reference"], "taxon_reference"),
    ):
        recs = run_datasets(["taxon", *args])
        if recs:
            return recs[0], tier

    if taxid:
        parent = _species_taxid(taxid)
        if parent:
            recs = run_datasets(["taxon", str(parent), "--reference"])
            if recs:
                return recs[0], "species_rollup"

    # Nothing is designated reference — pick the best live annotated RefSeq
    # assembly ourselves.
    recs = run_datasets(["taxon", key, "--assembly-source", "RefSeq",
                         "--annotated", "--limit", "50"])
    live = [r for r in recs
            if r.get("assembly_info", {}).get("assembly_status") == "current"]
    if live:
        return sorted(live, key=_rank_candidate)[0], "best_ranked"
    return None, "unresolved"


# ---------------------------------------------------------------------------
# Classification
# ---------------------------------------------------------------------------
def lineage(accession: str) -> str:
    """`GCF_000003025.6` -> `GCF_000003025` (version stripped)."""
    return accession.rsplit(".", 1)[0]


def classify(row: dict, rec: dict | None) -> dict:
    """Decide what, if anything, should happen to one genomes row."""
    old = row["accession_number"]
    out = {
        "genome_id": row.get("id"),
        "old_accession": old,
        "organism": row.get("species"),
        "common_name": row.get("common_name"),
        "has_reference_fasta": row.get("has_reference_fasta"),
    }

    if rec is None:
        # Exit code was 0 but the record never came back: NCBI does not know
        # this accession at all (withdrawn outright, or a typo at ingest).
        out.update(action="review", classification="not_in_ncbi",
                   detail="NCBI returned no record for this accession")
        return out

    info = rec.get("assembly_info", {})
    status = info.get("assembly_status")
    current = rec.get("current_accession")
    organism = rec.get("organism", {})
    out["organism"] = organism.get("organism_name") or out["organism"]
    out["tax_id"] = organism.get("tax_id")
    out["old_assembly_name"] = info.get("assembly_name")
    out["assembly_status"] = status

    # Case 1 — the version moved and NCBI told us where to.
    if current and current != old:
        out.update(
            action="update",
            classification="version_bump",
            new_accession=current,
            resolution="current_accession",
            same_lineage=lineage(current) == lineage(old),
            detail=f"superseded by {current}",
        )
        return out

    # Case 2 — alive and current. Nothing to do.
    if status == "current":
        out.update(action="none", classification="current")
        return out

    # Case 3 — suppressed (or otherwise not current) with current_accession
    # pointing back at itself. The only route to a successor is the taxon.
    out.update(action="pending_taxon", classification="suppressed")
    return out


def enrich_replacement(entry: dict, rec: dict, tier: str) -> None:
    """Attach the taxon-resolved replacement to a suppressed entry."""
    info = rec.get("assembly_info", {})
    new = rec.get("current_accession") or rec.get("accession")
    entry.update(
        action="update",
        new_accession=new,
        new_paired_accession=rec.get("paired_accession"),
        new_assembly_name=info.get("assembly_name"),
        new_refseq_category=info.get("refseq_category"),
        new_has_annotation=bool(rec.get("annotation_info")),
        resolution=tier,
        same_lineage=lineage(new) == lineage(entry["old_accession"]),
        detail=f"{entry['old_accession']} suppressed; replaced via {tier}",
    )


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------
def rows_from_db(database_url: str | None) -> list[dict]:
    """Read the genome rows with a single read-only `psql` SELECT.

    Deliberately a subprocess and deliberately read-only: this service holds no
    Postgres driver, and all mutation belongs to ActiveRecord.
    """
    sql = ("SELECT id, accession_number, COALESCE(species,''), "
           "COALESCE(common_name,''), (reference_fasta_path IS NOT NULL) "
           "FROM genomes ORDER BY id")
    cmd = ["psql", "-tAF", "\x1f", "-c", sql]
    env = dict(os.environ)
    if database_url:
        cmd.insert(1, database_url)
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=120)
    if proc.returncode != 0:
        raise RuntimeError(f"psql read failed: {proc.stderr.strip()}")

    rows = []
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        parts = line.split("\x1f")
        if len(parts) < 5:
            continue
        rows.append({
            "id": int(parts[0]),
            "accession_number": parts[1],
            "species": parts[2] or None,
            "common_name": parts[3] or None,
            "has_reference_fasta": parts[4] == "t",
        })
    return rows


def rows_from_accessions(accessions: list[str]) -> list[dict]:
    return [{"id": None, "accession_number": a, "species": None,
             "common_name": None, "has_reference_fasta": None}
            for a in accessions]


# ---------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------
TSV_COLUMNS = [
    "genome_id", "old_accession", "new_accession", "classification",
    "resolution", "same_lineage", "assembly_status", "organism", "tax_id",
    "old_assembly_name", "new_assembly_name", "new_has_annotation",
    "has_reference_fasta", "collides_with", "detail",
]


def write_tsv(path: Path, entries: list[dict]) -> None:
    with path.open("w") as fh:
        fh.write("\t".join(TSV_COLUMNS) + "\n")
        for e in entries:
            fh.write("\t".join(str(e.get(c, "") if e.get(c) is not None else "")
                               for c in TSV_COLUMNS) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Resolve outdated NCBI accessions in the genomes table.")
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--from-db", action="store_true",
                     help="read accessions from the genomes table via psql (read-only)")
    src.add_argument("--accessions-file", type=Path,
                     help="file of accessions, one per line")
    src.add_argument("--accession", action="append", metavar="GCF_...",
                     help="check a single accession (repeatable)")
    ap.add_argument("--database-url", default=os.getenv("DATABASE_URL"),
                    help="libpq URL for --from-db (default: $DATABASE_URL / libpq env)")
    ap.add_argument("--out", type=Path, default=Path("accession_plan.json"),
                    help="where to write the JSON plan")
    ap.add_argument("--tsv", type=Path, help="also write a reviewable TSV")
    ap.add_argument("--limit", type=int, help="only process the first N rows (smoke test)")
    args = ap.parse_args()

    if args.from_db:
        rows = rows_from_db(args.database_url)
        source = "db"
    elif args.accessions_file:
        rows = rows_from_accessions(
            [l.strip() for l in args.accessions_file.read_text().splitlines() if l.strip()])
        source = str(args.accessions_file)
    else:
        rows = rows_from_accessions(args.accession)
        source = "cli"

    if args.limit:
        rows = rows[:args.limit]

    bad = [r["accession_number"] for r in rows
           if not ACCESSION_RE.match(r["accession_number"])]
    if bad:
        print(f"! {len(bad)} malformed accession(s), e.g. {bad[:3]} — "
              f"they will be reported as review items", file=sys.stderr)

    print(f"Checking {len(rows)} accession(s) against NCBI ...", file=sys.stderr)
    found = summarize_accessions([r["accession_number"] for r in rows])

    entries = [classify(r, found.get(r["accession_number"])) for r in rows]

    # Only suppressed rows need the (slower, one-call-per-taxon) taxon lookup.
    # Cache by taxon: three taxa in this database hold two suppressed rows each.
    pending = [e for e in entries if e["action"] == "pending_taxon"]
    print(f"{len(pending)} suppressed accession(s) need a taxon lookup ...", file=sys.stderr)
    cache: dict[str, tuple[dict | None, str]] = {}
    for i, entry in enumerate(pending, 1):
        key = str(entry.get("tax_id") or entry.get("organism") or "")
        if key not in cache:
            cache[key] = resolve_by_taxon(entry.get("tax_id"), entry.get("organism"))
        rec, tier = cache[key]
        if rec:
            enrich_replacement(entry, rec, tier)
        else:
            entry.update(action="review", classification="unresolved",
                         detail="suppressed and no live RefSeq assembly found for this taxon")
        print(f"  [{i}/{len(pending)}] {entry['old_accession']} -> "
              f"{entry.get('new_accession', 'REVIEW')}", file=sys.stderr)

    # The taxon path already carries the replacement's metadata; version bumps
    # do not. Whether the replacement is annotated decides whether the GFF3
    # exon/intron pass can run against it at all, so it is worth one more
    # batch call to record that up front rather than discovering it later.
    bump_targets = sorted({e["new_accession"] for e in entries
                           if e["action"] == "update" and not e.get("new_assembly_name")})
    if bump_targets:
        print(f"Fetching metadata for {len(bump_targets)} replacement(s) ...", file=sys.stderr)
        target_recs = summarize_accessions(bump_targets)
        for e in entries:
            if e["action"] != "update" or e.get("new_assembly_name"):
                continue
            rec = target_recs.get(e.get("new_accession") or "")
            if not rec:
                continue
            info = rec.get("assembly_info", {})
            e["new_assembly_name"] = info.get("assembly_name")
            e["new_refseq_category"] = info.get("refseq_category")
            e["new_has_annotation"] = bool(rec.get("annotation_info"))
            e["new_paired_accession"] = rec.get("paired_accession")

    # A suppressed pair like GCF_000340665.1 / .2 resolves to one replacement.
    # accession_number is uniquely indexed, so applying both would fail — flag
    # the clash instead of letting the update blow up mid-run.
    by_new: dict[str, list[dict]] = defaultdict(list)
    for e in entries:
        if e["action"] == "update":
            by_new[e["new_accession"]].append(e)
    for new, group in by_new.items():
        if len(group) > 1:
            for e in group:
                e["collides_with"] = ",".join(
                    str(g["old_accession"]) for g in group if g is not e)
                e["action"] = "review"
                e["detail"] = (f"{len(group)} rows resolve to {new}; "
                               f"merge or delete the duplicates first")

    # A replacement may already sit in the table under its own row: the DB then
    # holds both the stale accession and its successor, so the old row is a
    # duplicate to merge, not an identifier to rename. Renaming would collide
    # with the unique index on accession_number, and deciding which row keeps
    # the derived artifacts is a judgement call — route it to review.
    existing = {r["accession_number"]: r.get("id") for r in rows}
    for e in entries:
        if e["action"] != "update":
            continue
        holder = existing.get(e["new_accession"])
        if holder is not None and holder != e.get("genome_id"):
            e["action"] = "review"
            e["classification"] = "duplicate_of_existing_row"
            e["collides_with"] = f"genome_id={holder}"
            e["detail"] = (f"{e['new_accession']} is already row {holder}; merge or "
                           f"delete row {e.get('genome_id')} rather than renaming it")

    updates = [e for e in entries if e["action"] == "update"]
    reviews = [e for e in entries if e["action"] == "review"]
    ok = [e for e in entries if e["action"] == "none"]

    plan = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "source": source,
        "counts": {
            "checked": len(entries),
            "current": len(ok),
            "update": len(updates),
            "review": len(reviews),
            "duplicate_rows": sum(1 for e in reviews
                                  if e["classification"] == "duplicate_of_existing_row"),
            "version_bump": sum(1 for e in updates if e["classification"] == "version_bump"),
            "suppressed_replaced": sum(1 for e in updates if e["classification"] == "suppressed"),
            "coordinates_change": sum(1 for e in updates if not e.get("same_lineage")),
            "update_with_existing_fasta": sum(1 for e in updates if e.get("has_reference_fasta")),
            "replacement_unannotated": sum(1 for e in updates
                                           if e.get("new_has_annotation") is False),
        },
        "updates": updates,
        "review": reviews,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(plan, indent=2) + "\n")
    if args.tsv:
        write_tsv(args.tsv, updates + reviews)

    c = plan["counts"]
    print("\n" + "=" * 62, file=sys.stderr)
    print(f"  checked ................ {c['checked']}", file=sys.stderr)
    print(f"  already current ........ {c['current']}", file=sys.stderr)
    print(f"  to update .............. {c['update']}", file=sys.stderr)
    print(f"     version bump ........ {c['version_bump']}", file=sys.stderr)
    print(f"     suppressed/replaced . {c['suppressed_replaced']}", file=sys.stderr)
    print(f"  needs manual review .... {c['review']}", file=sys.stderr)
    if c["duplicate_rows"]:
        print(f"     stale duplicate rows  {c['duplicate_rows']}  "
              f"(successor already in table)", file=sys.stderr)
    print(f"\n  new coordinates (rebuild FASTA/GFF): {c['coordinates_change']}", file=sys.stderr)
    print(f"  of which already have a FASTA on disk: "
          f"{c['update_with_existing_fasta']}", file=sys.stderr)
    if c["replacement_unannotated"]:
        print(f"  ! replacements with NO NCBI annotation (no GFF3): "
              f"{c['replacement_unannotated']}", file=sys.stderr)
    print("=" * 62, file=sys.stderr)
    print(f"\nplan written to {args.out}", file=sys.stderr)
    if args.tsv:
        print(f"TSV written to {args.tsv}", file=sys.stderr)
    print("\nNothing was written to PostgreSQL. To apply:\n"
          f"  bin/rails 'genomes:apply_accession_plan[{args.out}]'", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
