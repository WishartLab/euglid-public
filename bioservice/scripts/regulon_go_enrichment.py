#!/usr/bin/env python3
"""GO biological processes shared by each transcription factor's targets.

Run by `rake regulatory:go_terms` (lib/tasks/regulatory.rake) with goatools
(Klopfenstein et al. 2018) installed: GO_ENRICHMENT_PYTHON names a Python that
has it, kept apart from the bioservice environment. Inputs are files Rails
writes; this script reads no database.

  --associations  TSV: NCBI Gene ID, then its GO biological-process IDs ("GO:...;GO:...")
  --regulons      TSV: factor Gene ID, target Gene ID (one link per line)
  --obo           go-basic.obo
  --out           TSV written: factor, GO ID, name, targets with the term,
                  targets tested, genome genes with the term, genes tested,
                  fold enrichment, BH-adjusted p

Annotations are propagated up the GO graph (goatools propagate_counts); the
population is every gene with a biological-process annotation; each factor's
study set is its annotated targets. Factors with fewer than --min-targets
annotated targets are skipped. A term is kept when its Benjamini-Hochberg
p is below --alpha, it is over-represented, and it annotates between
--min-term-size and --max-term-size genes of the genome (propagation lifts
every annotation to broad parents such as "regulation of RNA biosynthetic
process"; the size window keeps the specific processes), at most --top per
factor.
"""
import argparse
import csv
import multiprocessing
import sys

from goatools.go_enrichment import GOEnrichmentStudy
from goatools.obo_parser import GODag


def read_associations(path, dag):
    assoc = {}
    with open(path) as handle:
        for gene, terms in csv.reader(handle, delimiter="\t"):
            ids = {t for t in terms.split(";") if t in dag and dag[t].namespace == "biological_process"}
            if ids:
                assoc[gene] = ids
    return assoc


def read_regulons(path):
    regulons = {}
    with open(path) as handle:
        for factor, target in csv.reader(handle, delimiter="\t"):
            regulons.setdefault(factor, set()).add(target)
    return regulons


# Set before the worker pool forks, so each worker shares it copy-on-write.
STUDY = None
ARGS = None


def enrich(item):
    factor, annotated = item
    results = [r for r in STUDY.run_study(annotated, prt=None)
               if r.enrichment == "e" and r.p_fdr_bh < ARGS.alpha
               and ARGS.min_term_size <= r.ratio_in_pop[0] <= ARGS.max_term_size]
    results.sort(key=lambda r: (r.p_fdr_bh, -r.ratio_in_study[0], r.GO))
    rows = []
    for r in results[: ARGS.top]:
        k, n = r.ratio_in_study
        big_k, big_n = r.ratio_in_pop
        fold = (k / n) / (big_k / big_n) if n and big_k else 0.0
        rows.append([factor, r.GO, r.name, k, n, big_k, big_n, f"{fold:.3f}", f"{r.p_fdr_bh:.3e}"])
    return rows


def main(argv=None):
    global STUDY, ARGS
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--associations", required=True)
    parser.add_argument("--regulons", required=True)
    parser.add_argument("--obo", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--min-targets", type=int, default=10)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--top", type=int, default=15)
    parser.add_argument("--min-term-size", type=int, default=5)
    parser.add_argument("--max-term-size", type=int, default=500)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args(argv)
    ARGS = args

    dag = GODag(args.obo, optional_attrs=set(), prt=None)
    assoc = read_associations(args.associations, dag)
    population = set(assoc)
    STUDY = GOEnrichmentStudy(population, assoc, dag, propagate_counts=True, alpha=args.alpha,
                              methods=["fdr_bh"], log=None)
    regulons = read_regulons(args.regulons)
    work = [(factor, targets & population) for factor, targets in sorted(regulons.items())]
    work = [(factor, annotated) for factor, annotated in work if len(annotated) >= args.min_targets]
    if args.threads > 1:
        with multiprocessing.get_context("fork").Pool(args.threads) as pool:
            batches = pool.map(enrich, work, chunksize=1)
    else:
        batches = [enrich(item) for item in work]
    kept = 0
    with open(args.out, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for rows in batches:
            writer.writerows(rows)
            kept += len(rows)
    print(f"{len(work)} factors tested, {kept} enriched terms, population {len(population)} genes", file=sys.stderr)


if __name__ == "__main__":
    main()
