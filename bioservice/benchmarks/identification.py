"""V1: leave-one-out reference identification over the built collection.

From bioservice/:
  python benchmarks/identification.py --manifest identification.json --out ../data/benchmarks/identification-run

The manifest (``bundle exec rake benchmarks:identification_manifest``) lists
every complete reference with its taxonomy and its two matching signatures,
``genome.sig`` and ``proteome.sig``. Every reference is a query in turn. At each
level (species, genus, family) the references sharing the query's taxon at that
level are removed with it, and the rest are ranked the way FASTA matching ranks
them. The truth is the remaining references that share the deepest rank with
the query; a hit is a truth reference at rank 1 (top-1) or within the five
offered (top-5).

Methods, scored on the same pairs:
  dna      max containment of the genome sketches (k=31), the DNA tier.
  protein  share of the reference's proteome k-mers found in the query's
           (services/protein_tier.py).
  tiered   what matching does: the DNA ranking, unless its best candidate's
           ANI estimate is below ``settings.protein_tier_below_ani`` or
           withheld (below the ANI floor), then the protein ranking.

``bands.csv`` gives DNA and protein top-1 by the band of the best DNA
candidate's ANI estimate, which is how the start of the protein tier was set.

A query's proteome sketch stands in for its six-frame translation: both hold
its coding k-mers, though the translation lacks those spanning exon junctions
and adds those of non-coding frames. FASTA_PIPELINE.md records the check of
this on translated genomes.

For the best protein candidate it also makes the claim matching makes, the
rank the query likely shares with it (``likely_shared_rank``, from that
reference's containment in the rest of the pool), and checks it against the
taxonomy: a claim is right when the query shares at least that rank.

Both all-against-all searches run branchwater manysearch (``BRANCHWATER_SOURMASH``
or tools/branchwater.py's candidates). No Rails callbacks or database access;
raw files stay outside git, and only the summaries are published.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config import settings
from services.protein_tier import PROTEIN_TIER_POLICY, likely_shared_rank
from services.run_receipt import sha256_file
from tools import branchwater

RANKS = ("species", "genus", "family", "order", "class", "phylum", "kingdom")
LEVELS = ("species", "genus", "family")
TOP = 5
csv.field_size_limit(sys.maxsize)


def load_manifest(path):
    manifest = json.loads(Path(path).read_text())
    if manifest.get("schema_version") != 1 or manifest.get("kind") != "identification":
        raise ValueError("Manifest requires schema_version=1 and kind=identification")
    references = manifest["references"]
    if len({r["accession"] for r in references}) != len(references):
        raise ValueError("Duplicate reference accession")
    for reference in references:
        for key in ("genome_signature", "proteome_signature"):
            if not Path(reference[key]).is_file():
                raise ValueError(f"{reference['accession']}: {key} {reference[key]} is missing")
    return manifest


def all_against_all(signatures, out, *, moltype, ksize, scaled, threads, binary):
    """{query: {reference: (max containment, reference-in-query containment,
    max-containment ANI or None)}} for every pair sharing a hash, keyed by
    accession."""
    pathlist = out.with_suffix(".txt")
    pathlist.write_text("".join(f"{path}\n" for path in signatures.values()))
    # manysearch names rows by sketch MD5; identical sketches share one.
    names = defaultdict(list)
    from sourmash import load_file_as_signatures
    for accession, path in signatures.items():
        signature, = load_file_as_signatures(str(path), ksize=ksize, select_moltype=moltype)
        names[signature.md5sum()].append(accession)
    log = out.with_suffix(".log")
    with log.open("w") as handle:
        code = subprocess.run([binary, "scripts", "manysearch", str(pathlist), str(pathlist), "-o", str(out),
                               "-k", str(ksize), "-s", str(scaled), "-m", moltype, "-t", "0", "-A", "-N",
                               "-c", str(threads)], stdout=handle, stderr=subprocess.STDOUT).returncode
    if code != 0:
        raise RuntimeError(f"manysearch failed (rc={code}); see {log}")
    scores = defaultdict(dict)
    with out.open(newline="") as handle:
        for row in csv.DictReader(handle):
            ani = row.get("max_containment_ani")
            pair = (float(row["max_containment"]), float(row["containment_target_in_query"]),
                    float(ani) if ani not in (None, "") else None)
            for query in names[row["query_md5"]]:
                for reference in names[row["match_md5"]]:
                    if query != reference:
                        scores[query][reference] = pair
    return scores


def deepest_shared(lineage, other):
    return next((i for i, rank in enumerate(RANKS) if lineage.get(rank) and lineage[rank] == other.get(rank)),
                len(RANKS))


def ranking(found, pool):
    """Pool references sharing a hash with the query, best first, ties by accession."""
    return sorted(((r, found[r]) for r in pool if r in found), key=lambda item: (-item[1], item[0]))


def band(containment, ani, floor):
    """The confirmation panel's band for the best DNA candidate."""
    if containment < floor or ani is None:
        return "below the ANI floor"
    return "95% or more" if ani >= 0.95 else "90-95%" if ani >= 0.90 else "floor to 90%"


def evaluate(lineages, dna, protein, floor, below_ani):
    rows = []
    for query in sorted(lineages):
        lineage = lineages[query]
        for level in LEVELS:
            if not lineage.get(level):
                continue
            pool = [r for r in lineages if r != query and lineages[r].get(level) != lineage[level]]
            depths = {r: deepest_shared(lineage, lineages[r]) for r in pool}
            best = min(depths.values(), default=len(RANKS))
            if best >= len(RANKS):
                continue
            truth = {r for r, depth in depths.items() if depth == best}
            by_dna = ranking({r: s[0] for r, s in dna.get(query, {}).items()}, pool)
            by_protein = ranking({r: s[1] for r, s in protein.get(query, {}).items()}, pool)
            best_ani = dna[query][by_dna[0][0]][2] if by_dna else None
            below_floor = not by_dna or by_dna[0][1] < floor
            protein_tier = below_floor or best_ani is None or best_ani < below_ani
            methods = {"dna": by_dna, "protein": by_protein,
                       "tiered": (by_protein or by_dna) if protein_tier else by_dna}
            row = {"query": query, "level": level, "truth_rank": RANKS[best], "truth_references": len(truth),
                   "pool": len(pool), "best_dna_containment": by_dna[0][1] if by_dna else 0.0,
                   "best_dna_ani": best_ani, "band": band(by_dna[0][1] if by_dna else 0.0, best_ani, floor),
                   "below_ani_floor": below_floor, "protein_tier": protein_tier}
            for name, ranked in methods.items():
                row[f"{name}_top1"] = bool(ranked) and ranked[0][0] in truth
                row[f"{name}_top{TOP}"] = any(r in truth for r, _ in ranked[:TOP])
            if by_protein:
                best, containment = by_protein[0]
                profile = {r: protein[r][best][1] for r in pool if best in protein.get(r, {})}
                rank, _taxon = likely_shared_rank(containment, best, profile, {r: lineages[r] for r in pool})
                row["claimed_rank"] = rank
                row["claim_right"] = (None if rank is None
                                      else deepest_shared(lineage, lineages[best]) <= RANKS.index(rank))
            rows.append(row)
    return rows


def summarize(rows):
    summary = []
    for level in LEVELS:
        for subset, label in ((lambda r: True, "all"), (lambda r: r["below_ani_floor"], "below_ani_floor")):
            chosen = [r for r in rows if r["level"] == level and subset(r)]
            for method in ("dna", "protein", "tiered"):
                summary.append({"level": level, "queries": label, "method": method, "n": len(chosen),
                                "top1": round(sum(r[f"{method}_top1"] for r in chosen) / len(chosen), 4) if chosen else None,
                                f"top{TOP}": round(sum(r[f"{method}_top{TOP}"] for r in chosen) / len(chosen), 4) if chosen else None})
    return summary


def bands(rows):
    out = []
    for level in LEVELS:
        for name in ("95% or more", "90-95%", "floor to 90%", "below the ANI floor"):
            chosen = [r for r in rows if r["level"] == level and r["band"] == name]
            if chosen:
                out.append({"level": level, "band": name, "n": len(chosen),
                            "dna_top1": round(sum(r["dna_top1"] for r in chosen) / len(chosen), 4),
                            "protein_top1": round(sum(r["protein_top1"] for r in chosen) / len(chosen), 4)})
    return out


def rank_claims(rows):
    """Per level and claimed rank: how many claims, and the share right."""
    out = []
    for level in LEVELS:
        chosen = [r for r in rows if r["level"] == level and "claimed_rank" in r]
        for rank in [*PROTEIN_TIER_POLICY["ranks"], None]:
            claims = [r for r in chosen if r["claimed_rank"] == rank]
            if claims:
                right = [r for r in claims if r["claim_right"]]
                out.append({"level": level, "claimed_rank": rank or "none", "claims": len(claims),
                            "right": round(len(right) / len(claims), 4) if rank else None})
    return out


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=16)
    args = parser.parse_args()
    binary = branchwater.sourmash_binary()
    if binary is None:
        parser.error("branchwater's manysearch is required (set BRANCHWATER_SOURMASH)")
    manifest = load_manifest(args.manifest)
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    references = manifest["references"]
    lineages = {r["accession"]: r["lineage"] for r in references}
    sketch = PROTEIN_TIER_POLICY["sketch"]
    dna = all_against_all({r["accession"]: r["genome_signature"] for r in references}, args.out / "dna.csv",
                          moltype="DNA", ksize=settings.sourmash_ksize, scaled=settings.sourmash_scaled,
                          threads=args.threads, binary=binary)
    protein = all_against_all({r["accession"]: r["proteome_signature"] for r in references}, args.out / "protein.csv",
                              moltype=sketch["moltype"], ksize=sketch["ksize"], scaled=sketch["scaled"],
                              threads=args.threads, binary=binary)
    rows = evaluate(lineages, dna, protein, settings.sourmash_ani_min_containment, settings.protein_tier_below_ani)
    write_csv(args.out / "queries.csv", rows)
    summary_rows = summarize(rows)
    write_csv(args.out / "summary.csv", summary_rows)
    claims = rank_claims(rows)
    write_csv(args.out / "rank_claims.csv", claims)
    by_band = bands(rows)
    write_csv(args.out / "bands.csv", by_band)
    git = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True,
                         cwd=Path(__file__).resolve().parent)
    (args.out / "summary.json").write_text(json.dumps({
        "schema_version": 1, "kind": "identification", "date": datetime.now(timezone.utc).isoformat(),
        "git_sha": git.stdout.strip(), "harness_sha256": sha256_file(__file__),
        "manifest_sha256": sha256_file(args.manifest), "platform": platform.platform(),
        "references": len(references), "ani_floor": settings.sourmash_ani_min_containment,
        "dna_sketch": {"ksize": settings.sourmash_ksize, "scaled": settings.sourmash_scaled},
        "protein_tier": PROTEIN_TIER_POLICY, "wall_seconds": round(time.monotonic() - started, 1),
        "protein_tier_below_ani": settings.protein_tier_below_ani,
        "summary": summary_rows, "bands": by_band, "rank_claims": claims, "limitations": manifest.get("limitations", []) + [
            "Truth is NCBI taxonomy, not measured identity: within a rank, a reference closer by sequence is not "
            "preferred over a more distant one.",
            "Each query's proteome sketch stands in for its six-frame translation (see FASTA_PIPELINE.md).",
            "The collection's own references are the queries, so the result describes uploads from taxa near it."]},
        indent=2))
    print(json.dumps(summary_rows, indent=2))


if __name__ == "__main__":
    main()
