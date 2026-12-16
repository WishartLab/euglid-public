"""Combine transfer-ladder runs and Helixer's scores into one report that Rails
publishes (docs/FASTA_PIPELINE.md, "Scientific accuracy benchmarks").

From bioservice/:
    python benchmarks/ladder_report.py --manifest ladders.json \\
        --run runs/yeast --run runs/fly ... [--helixer runs/helixer] --out runs/ladders

Each --run is an ``accuracy.py --ladder`` output folder and --helixer a
``helixer_kit.py score`` folder. Every run must be completed, made from the same
manifest and the same harness code, and together the runs must cover every
pair in the manifest once (--allow-partial relaxes coverage for a pilot report,
which Rails refuses to publish).

For each method the report fits coding-gene recall against amino-acid identity
(AAI) between query and reference with isotonic regression: recall may only
fall as the reference grows more distant. It states the AAI at which that fit
crosses 90%, 70% and 50% recall, with the two measured pairs that bracket the
crossing. Helixer predicts without a reference, so it has no cutoff: its recall
on each query is drawn as a band.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import statistics
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from services.run_receipt import sha256_file
from benchmarks.accuracy import LADDER_LIMITATIONS, annotation_notes
from benchmarks.helixer_kit import training_note, training_pool

# Fixed order: each method keeps its colour and marker in every figure.
METHODS = ("EUGLID", "liftoff", "lifton", "synteny", "blast_style")
LABELS = {"EUGLID": "EUGLID", "liftoff": "Liftoff", "lifton": "LiftOn", "synteny": "Synteny (liftOver)",
          "blast_style": "BLAST-style (MMseqs2)", "Helixer": "Helixer (de novo)"}
DESCRIPTIONS = {
    "EUGLID": "EUGLID's submission comparison as it runs for an upload: minimap2 projection of reference genes plus "
              "miniprot placement of reference proteins.",
    "liftoff": "Liftoff at its defaults: each reference gene aligned to the query with minimap2.",
    "lifton": "LiftOn at its defaults: Liftoff and miniprot alignments combined per transcript.",
    "synteny": "Reference transcripts lifted with UCSC liftOver (-minMatch=0.1, its cross-species setting) through "
               "whole-genome minimap2 asm20 alignments, chained across unaligned sequence with UCSC axtChain (its "
               "distant-species gap costs) and netted with chainNet so each reference region keeps its best chain.",
    "blast_style": "Each reference protein searched against the query genome with MMseqs2 (translated, e ≤ 1e-5); its "
                   "collinear hits chained within 50 kb and the best chain's span taken as the gene. Spans only.",
    "Helixer": "Helixer de novo prediction with its lineage model, run on a separate GPU host; no reference is used.",
    "aai": "Mean identity of reciprocal best DIAMOND hits (--sensitive, e ≤ 1e-5, ≥50% of the shorter protein) "
           "between one representative protein per gene of each assembly.",
    "coding_recall": "Share of the query's own protein-coding genes matched one-to-one, same strand, at span "
                     "intersection/union ≥ 0.5.",
}
THRESHOLDS = (0.9, 0.7, 0.5)
# A refusal (EUGLID declining a pair whose DNA does not align) is scored: the
# uploader receives no genes, so its recall is 0. A crash or time-out is not.
SCORED = ("completed", "refused")

# Light chart surface and ink, and the categorical slots in fixed order
# (validated for colour-vision deficiency with the dataviz palette checks).
SURFACE, INK, INK_2, MUTED, GRID, AXIS = "#fcfcfb", "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
COLOURS = {"EUGLID": "#2a78d6", "liftoff": "#eb6834", "lifton": "#1baf7a", "synteny": "#eda100",
           "blast_style": "#e87ba4", "Helixer": "#008300"}
MARKERS = {"EUGLID": "o", "liftoff": "s", "lifton": "^", "synteny": "D", "blast_style": "v"}


def isotonic(points):
    """Pool-adjacent-violators: the non-decreasing least-squares fit of y on x.
    ``points`` are (x, y) pairs; returns [(x, fitted y)] sorted by x."""
    blocks = []  # [sum, count, xs]
    for x, y in sorted(points):
        blocks.append([y, 1, [x]])
        while len(blocks) > 1 and blocks[-2][0] / blocks[-2][1] > blocks[-1][0] / blocks[-1][1]:
            total, count, xs = blocks.pop()
            blocks[-1][0] += total
            blocks[-1][1] += count
            blocks[-1][2] += xs
    return [(x, total / count) for total, count, xs in blocks for x in xs]


def crossing(fit, threshold):
    """Where the fit of recall on AAI reaches ``threshold``: the lowest AAI at
    which it holds, interpolated between the two bracketing pairs.
    {state, aai, bracket}: state "crossed", "holds_throughout" (every measured
    pair reaches it; the crossing lies below the most distant pair) or
    "never_reached"."""
    if not fit:
        return {"state": "unmeasured", "aai": None, "bracket": None}
    if fit[0][1] >= threshold:
        return {"state": "holds_throughout", "aai": None, "bracket": [None, fit[0][0]]}
    above = next((i for i, (_x, y) in enumerate(fit) if y >= threshold), None)
    if above is None:
        return {"state": "never_reached", "aai": None, "bracket": [fit[-1][0], None]}
    (x0, y0), (x1, y1) = fit[above - 1], fit[above]
    return {"state": "crossed", "aai": x0 + (threshold - y0) / (y1 - y0) * (x1 - x0), "bracket": [x0, x1]}


def load_runs(paths, manifest_sha256):
    runs, rows, covered = [], [], {}
    for path in paths:
        summary = json.loads((path / "summary.json").read_text())
        if summary.get("kind") != "ladder" or summary.get("status") != "completed":
            raise ValueError(f"{path}: not a completed ladder run")
        if summary["manifest_sha256"] != manifest_sha256:
            raise ValueError(f"{path}: made from a different manifest")
        for pair in summary["pairs"]:
            key = (pair["query"], pair["reference"])
            if key in covered:
                raise ValueError(f"{path}: pair {key[0]} <- {key[1]} also in {covered[key]}")
            covered[key] = path.name
        runs.append({"name": path.name, "summary_sha256": sha256_file(path / "summary.json"),
                     **{key: summary.get(key) for key in ("date", "git_sha", "working_tree_diff_sha256", "harness_sha256",
                                                          "code_sha256", "source_sha256", "software_versions",
                                                          "parameters", "wall_seconds", "platform")}})
        rows += summary["transfer"]
    # The code that measured: the harness, its methods and the pipeline. The
    # report script and the Helixer kit may change without re-running.
    measured = lambda r: [r["harness_sha256"], (r.get("code_sha256") or {}).get("transfer_methods.py"), r.get("source_sha256")]
    if len({json.dumps(measured(r)) for r in runs}) > 1:
        raise ValueError("Runs were made with different harness code; re-run them with one version")
    return runs, rows, set(covered)


COUNT = re.compile(r"\d+(?:\.\d+)?")


def tool_warnings(rows):
    """Each method's warnings stated once, with the number of pairs they arose
    on; a count that varies between pairs is given as its range ("LiftOn on 9
    of 40 pairs: 2–13 parentless transcript rows ...")."""
    pairs = defaultdict(set)
    found = defaultdict(dict)  # (method, warning with its counts blanked) -> {pair: counts}
    for row in rows:
        pair = (row["query"], row["reference"])
        pairs[row["method"]].add(pair)
        for warning in row.get("warnings") or []:
            found[row["method"], COUNT.sub("\0", warning)][pair] = COUNT.findall(warning)
    lines = []
    for (method, template), by_pair in found.items():
        spans = []
        for counts in zip(*by_pair.values()):
            low, high = min(counts, key=float), max(counts, key=float)
            spans.append(low if float(low) == float(high) else f"{low}–{high}")
        spans = iter(spans)
        text = re.sub("\0", lambda _match: next(spans), template)
        lines.append(f"{LABELS.get(method, method)} on {len(by_pair)} of {len(pairs[method])} pairs: {text}")
    return lines


def rungs(manifest, rows, helixer):
    """One row per pair: its distance and each method's coding recall."""
    names = {a["accession"]: a["taxonomy"].get("species") for a in manifest["assemblies"]}
    out = []
    for pair in manifest["pairs"]:
        mine = [r for r in rows if (r["query"], r["reference"]) == (pair["query"], pair["reference"])]
        if not mine:
            continue
        first = mine[0]
        out.append({"ladder": pair["ladder"], "query": pair["query"], "query_species": names.get(pair["query"]),
                    "reference": pair["reference"], "reference_species": names.get(pair["reference"]),
                    "left_out": pair["left_out"], "aai": first.get("aai"), "rbh_pairs": first.get("rbh_pairs"),
                    "alignment_identity": first.get("alignment_identity"), "aligned_fraction": first.get("aligned_fraction"),
                    **{f"{m}_coding_recall": next((r.get("coding_recall") for r in mine if r["method"] == m
                                                   and r.get("status") in SCORED), None) for m in METHODS},
                    **{f"{m}_status": next((r.get("status") for r in mine if r["method"] == m), "absent") for m in METHODS},
                    "Helixer_coding_recall": next((h.get("coding_recall") for h in helixer if h["query"] == pair["query"]
                                                   and h.get("status") == "completed"), None)})
    return out


def cutoffs(rows):
    out = []
    for method in METHODS:
        mine = [r for r in rows if r["method"] == method]
        usable = lambda r: r.get("status") in SCORED and r.get("aai") is not None and r.get("coding_recall") is not None
        scored = [(r["aai"], r["coding_recall"]) for r in mine if usable(r)]
        fit = isotonic(scored)
        out.append({"method": method, "label": LABELS[method], "pairs_scored": len(scored),
                    "pairs_not_scored": len(mine) - len(scored),
                    "not_scored": [f"{r['query']} <- {r['reference']}: {r.get('status')} {r.get('reason') or ''}".strip()
                                   for r in mine if not usable(r)],
                    "refused": [f"{r['query']} <- {r['reference']}: {r.get('reason')}" for r in mine
                                if r.get("status") == "refused"],
                    "aai_range": [min(a for a, _ in scored), max(a for a, _ in scored)] if scored else None,
                    "fit": [{"aai": x, "coding_recall": y} for x, y in fit],
                    "thresholds": {f"{t:.1f}": crossing(fit, t) for t in THRESHOLDS}})
    return out


def figure(path, rows, fits, helixer):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    plt.rcParams.update({"font.size": 10, "svg.fonttype": "none", "text.color": INK, "axes.labelcolor": INK_2,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    fig, ax = plt.subplots(figsize=(8, 5))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    scored = [r for r in rows if r["method"] in METHODS and r.get("status") in SCORED
              and r.get("aai") is not None and r.get("coding_recall") is not None]
    low = min([r["aai"] for r in scored] + [1.0])
    recalls = sorted(h["coding_recall"] for h in helixer if h.get("status") == "completed" and h.get("coding_recall") is not None)
    if recalls:
        ax.axhspan(recalls[0] * 100, recalls[-1] * 100, color=COLOURS["Helixer"], alpha=0.10, lw=0, zorder=1)
        ax.axhline(statistics.median(recalls) * 100, color=COLOURS["Helixer"], lw=2, ls=(0, (4, 3)), zorder=2)
    for method in METHODS:
        points = [(r["aai"] * 100, r["coding_recall"] * 100) for r in scored if r["method"] == method]
        if not points:
            continue
        ax.scatter([x for x, _ in points], [y for _, y in points], s=40, marker=MARKERS[method], color=COLOURS[method],
                   alpha=0.55, edgecolors=SURFACE, linewidths=1, zorder=3)
        fit = next(f["fit"] for f in fits if f["method"] == method)
        ax.plot([p["aai"] * 100 for p in fit], [p["coding_recall"] * 100 for p in fit], color=COLOURS[method], lw=2,
                zorder=4)
    if not scored and not recalls:
        ax.text(0.5, 0.5, "No transfer measurements", ha="center", transform=ax.transAxes, color=INK_2)
    ax.set_xlim(100.5, max(0, low * 100 - 3))  # identity falls to the right: references grow more distant
    ax.set_ylim(0, 102)
    ax.set_xlabel("Amino-acid identity between query and reference (AAI, %)")
    ax.set_ylabel("Coding genes recovered (recall, %)")
    ax.grid(axis="y", color=GRID, lw=0.75)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(AXIS)
    ax.tick_params(length=0)
    if scored or recalls:
        # Legend entries carry each method's marker shape as well as its colour.
        from matplotlib.lines import Line2D
        handles, labels = [], []
        for method in METHODS:
            if any(r["method"] == method for r in scored):
                handles.append(Line2D([], [], color=COLOURS[method], lw=2, marker=MARKERS[method], markersize=6))
                labels.append(LABELS[method])
        if recalls:
            handles.append(Line2D([], [], color=COLOURS["Helixer"], lw=2, ls=(0, (4, 3))))
            labels.append(f"{LABELS['Helixer']}: median, range")
        # matplotlib fills legend columns first; order the entries so they read across.
        columns = 3
        rows = -(-len(handles) // columns)
        order = [i * columns + j for j in range(columns) for i in range(rows) if i * columns + j < len(handles)]
        ax.legend([handles[k] for k in order], [labels[k] for k in order], loc="lower left", bbox_to_anchor=(0, 1.02),
                  ncol=columns, frameon=False, fontsize=9, labelcolor=INK_2, handlelength=2.2, columnspacing=1.4)
    ax.set_title("Lines: isotonic fit per method. Points: one query–reference pair each.", loc="left", fontsize=9,
                 color=MUTED, pad=48)
    fig.tight_layout()
    fig.savefig(path, facecolor=SURFACE)
    plt.close(fig)


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in row.items()} for row in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--run", type=Path, action="append", required=True)
    parser.add_argument("--helixer", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--allow-partial", action="store_true", help="a pilot report: not every pair need be run")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    manifest_sha256 = sha256_file(args.manifest)
    runs, rows, covered = load_runs(args.run, manifest_sha256)
    missing = [p for p in manifest["pairs"] if (p["query"], p["reference"]) not in covered]
    if missing and not args.allow_partial:
        raise ValueError(f"{len(missing)} pairs are in no run, first {missing[0]['query']} <- {missing[0]['reference']}")
    helixer, helixer_provenance = [], None
    if args.helixer:
        scored = json.loads((args.helixer / "helixer.json").read_text())
        helixer, helixer_provenance = scored["rows"], {**scored["provenance"], "date": scored["date"],
                                                      "sha256": sha256_file(args.helixer / "helixer.json")}
        by_accession = {a["accession"]: a for a in manifest["assemblies"]}
        helixer = [{**h, "helixer_training_pool": training_pool(by_accession[h["query"]])} for h in helixer]
    args.out.mkdir(parents=True, exist_ok=False)
    fits = cutoffs(rows)
    table = rungs(manifest, rows, helixer)
    cutoff_rows = [{"method": c["label"], "pairs_scored": c["pairs_scored"], "pairs_not_scored": c["pairs_not_scored"],
                    **{f"aai_at_{k}_recall": (round(v["aai"], 4) if v["aai"] is not None else v["state"])
                       for k, v in c["thresholds"].items()}} for c in fits]
    write_csv(args.out / "transfer.csv", rows + helixer)
    write_csv(args.out / "rungs.csv", table)
    write_csv(args.out / "cutoffs.csv", cutoff_rows)
    figure(args.out / "accuracy.svg", rows, fits, helixer)
    first = runs[0]
    # Each run lists the ladder notes and every pair's warnings for itself; the
    # report states the notes once and reads the pairs' own from their rows.
    limitations = list(dict.fromkeys(manifest.get("limitations", []) + list(LADDER_LIMITATIONS) + [
        "Cutoffs pool every query: a query whose own annotation differs in style from its references' lowers every "
        "method's recall at all distances alike.",
        "Several ladders ran at once on one host, so the recorded times show where each method spends its time, "
        "not how fast it runs alone.",
        "Pairs a method could not score (a failure or time-out) are left out of its fit and listed with it. "
        "A pair EUGLID refuses because its DNA does not align counts as 0% recall: the uploader receives no genes.",
        "These measurements describe transfer to the ladders' queries; they do not establish accuracy across eukaryotes "
        "or clinical validity."]
        + annotation_notes(rows) + tool_warnings(rows)
        + ([] if not missing else [f"Pilot report: {len(missing)} of {len(manifest['pairs'])} pairs not yet run."])
        + (training_note(helixer) if helixer else ["Helixer was not run for this report."])))
    summary = {"schema_version": 1, "measurement": "measured", "kind": "ladder", "status": "completed",
               "complete": not missing, "title": manifest["title"], "selection_text": manifest.get("selection"),
               "date": datetime.now(timezone.utc).isoformat(), "measured": [r["date"] for r in runs],
               "git_sha": first.get("git_sha"), "harness_sha256": first["harness_sha256"],
               "code_sha256": first.get("code_sha256"), "software_versions": first["software_versions"],
               "manifest_sha256": manifest_sha256, "runs": runs, "helixer_provenance": helixer_provenance,
               "methods": {LABELS.get(k, k): v for k, v in DESCRIPTIONS.items()},
               "thresholds": list(THRESHOLDS), "cutoffs": fits, "rungs": table, "transfer": rows, "helixer": helixer,
               "assemblies": [{key: value for key, value in a.items() if key != "files"}
                              | {"checksums": {k: v["sha256"] for k, v in a["files"].items()}} for a in manifest["assemblies"]],
               "pairs": manifest["pairs"], "limitations": limitations,
               "artifacts": {name: sha256_file(args.out / name)
                             for name in ("transfer.csv", "rungs.csv", "cutoffs.csv", "accuracy.svg")}}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(args.out / "summary.json")


if __name__ == "__main__":
    main()
