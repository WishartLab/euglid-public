"""Build the folder that runs Helixer, the transfer benchmark's de novo baseline,
on a GPU host, and score what comes back.

    python benchmarks/helixer_kit.py build --manifest ladders.json --kit /path/helixer-kit
    python benchmarks/helixer_kit.py score --manifest ladders.json --results /path/helixer-kit/results --out run

Here Helixer is the benchmark's baseline, run from the published container; the
submission pipeline's Helixer track uses the lab build on the RTX A6000 host
(docs/FASTA_PIPELINE.md, Helixer gene prediction). The kit holds each query genome Helixer has a
lineage model for, gzipped and checksummed, and run_helixer.sh, which runs them
in the published container at Helixer's defaults and records the image digest,
Helixer version, model checksums and times. Scoring reads the GFF3s with the
harness's own reader and scorer (benchmarks/accuracy.py), so Helixer is
measured exactly as the transfer methods are.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import stat
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

LINEAGES = ("fungi", "land_plant", "vertebrate", "invertebrate")

# Helixer's authors split each lineage's genomes into a training/validation
# pool and a held-out test set. These species of the ladders' queries are in
# the pool, listed with the assembly the authors used.
SPLIT_SOURCE = ("Holst et al. 2023, bioRxiv 10.1101/2023.02.06.527280v2, supplementary section S2.1, "
                "Tables S1-S4")
TRAINING_POOL = {
    "Saccharomyces cerevisiae": "GCF_000146045.2",
    "Arabidopsis thaliana": "TAIR10 (Phytozome 13)",
    "Oryza sativa": "Osativa v7.0 (Phytozome 13)",
    "Drosophila melanogaster": "GCF_000001215.4",
    "Caenorhabditis elegans": "GCF_000002985.6",
    "Mus musculus": "GCF_000001635.27",
    "Gallus gallus": "GCF_016699485.2",
    "Danio rerio": "GCF_000002035.6",
}


def training_pool(assembly):
    """"assembly" when Helixer's authors trained or validated on this very
    assembly, "species" when on another assembly of its species, else None."""
    binomial = " ".join(((assembly.get("taxonomy") or {}).get("species") or "").split()[:2])
    listed = TRAINING_POOL.get(binomial)
    if listed is None:
        return None
    return "assembly" if listed == assembly["accession"] else "species"


def training_note(rows):
    """The report's caveat when Helixer was not held out from the queries:
    ``rows`` are Helixer's, each with its query's training_pool()."""
    pooled = [row for row in rows if row.get("helixer_training_pool")]
    if not pooled:
        return []
    same = sum(row["helixer_training_pool"] == "assembly" for row in pooled)
    return [f"Helixer's recall is not a held-out measurement: its authors trained or validated its released models on "
            f"the species of {len(pooled)} of the {len(rows)} Helixer queries here ({same} of them the very assembly "
            f"scored) rather than holding them out for testing ({SPLIT_SOURCE}). It likely overstates Helixer's "
            "recall on a genome it has not seen."]

RUN_SCRIPT = r"""#!/usr/bin/env bash
# Run Helixer on every genome in manifest.tsv, for EUGLID's transfer benchmark.
#   ENGINE=docker ./run_helixer.sh       (default; needs the NVIDIA Container Toolkit)
#   ENGINE=apptainer ./run_helixer.sh    (no root needed)
# Results land in results/: one GFF3 per genome, timings.tsv, and the versions used.
# Copy results/ back to the EUGLID pipeline host to score it.
set -euo pipefail
cd "$(dirname "$0")"
ENGINE=${ENGINE:-docker}
IMAGE=${IMAGE:-gglyptodon/helixer-docker:latest}
mkdir -p results

if [ "$ENGINE" = docker ]; then
  docker pull "$IMAGE"
  PINNED=$(docker inspect --format '{{index .RepoDigests 0}}' "$IMAGE")
  helixer() { docker run --rm --gpus all -u "$(id -u):$(id -g)" -e HOME=/work -v "$PWD:/work" -w /work "$PINNED" "$@"; }
else
  [ -f helixer.sif ] || apptainer pull helixer.sif "docker://$IMAGE"
  PINNED="$IMAGE (helixer.sif sha256 $(sha256sum helixer.sif | cut -c1-64))"
  helixer() { apptainer run --nv --home "$PWD" --pwd "$PWD" helixer.sif "$@"; }
fi
echo "$PINNED" > results/image.txt

# The GPU must be visible inside the container.
helixer nvidia-smi -L | tee results/gpu.txt

# The four lineage models, downloaded once into this folder (HOME inside the container).
helixer fetch_helixer_models.py --all
find .local/share/Helixer/models -name '*.h5' -exec sha256sum {} + > results/models.sha256
helixer Helixer.py --version > results/helixer_version.txt 2>&1 || helixer pip show helixer > results/helixer_version.txt 2>&1 || true

printf 'accession\tlineage\tseconds\texit_status\n' > results/timings.tsv
tail -n +2 manifest.tsv | while IFS=$'\t' read -r accession lineage file sha256; do
  if [ -s "results/$accession.gff3" ]; then echo "$accession done already"; continue; fi
  echo "$(sha256sum "genomes/$file" | cut -c1-64)" | grep -qx "$sha256" || { echo "checksum differs: $file" >&2; exit 1; }
  start=$(date +%s)
  status=0
  helixer Helixer.py --fasta-path "genomes/$file" --lineage "$lineage" --species "$accession" \
    --gff-output-path "results/$accession.gff3" > "results/$accession.log" 2>&1 || status=$?
  printf '%s\t%s\t%s\t%s\n' "$accession" "$lineage" "$(( $(date +%s) - start ))" "$status" >> results/timings.tsv
  echo "$accession ($lineage): exit $status in $(( $(date +%s) - start )) s"
done
echo "Done. Copy the results/ folder back."
"""


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def lineages(manifest):
    """Each query's Helixer lineage: its own, or, for a same-species query, its
    reference's (a yeast strain is predicted with the fungal model)."""
    by_accession = {a["accession"]: a for a in manifest["assemblies"]}
    found = {}
    for pair in manifest["pairs"]:
        query = by_accession[pair["query"]]
        lineage = query.get("helixer_lineage") or by_accession[pair["reference"]].get("helixer_lineage")
        if lineage in LINEAGES:
            found[query["accession"]] = lineage
    return found


def build(args):
    manifest = json.loads(args.manifest.read_text())
    root = args.manifest.resolve().parent
    by_accession = {a["accession"]: a for a in manifest["assemblies"]}
    genomes = args.kit / "genomes"
    genomes.mkdir(parents=True, exist_ok=True)
    wanted = lineages(manifest)

    def pack(accession):
        source = root / by_accession[accession]["files"]["fasta"]["path"]
        target = genomes / f"{accession}.fna.gz"
        if not target.is_file():
            partial = target.with_suffix(".gz.partial")
            with open(source, "rb") as reader, gzip.open(partial, "wb", compresslevel=6) as writer:
                shutil.copyfileobj(reader, writer, 1 << 22)
            partial.replace(target)
        return accession, target.name, sha256(target)

    with ThreadPoolExecutor(4) as pool:
        packed = list(pool.map(pack, sorted(wanted)))
    with (args.kit / "manifest.tsv").open("w") as handle:
        handle.write("accession\tlineage\tfile\tsha256\n")
        for accession, name, digest in packed:
            handle.write(f"{accession}\t{wanted[accession]}\t{name}\t{digest}\n")
    script = args.kit / "run_helixer.sh"
    script.write_text(RUN_SCRIPT)
    script.chmod(script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)
    skipped = sorted({p["query"] for p in manifest["pairs"]} - set(wanted))
    print(f"kit {args.kit}: {len(packed)} genomes; no Helixer model for {', '.join(skipped) or 'none'}")


def score(args):
    """One row per query: Helixer's predictions against the query's annotation,
    with the harness's matching and scores."""
    from benchmarks.accuracy import materialize, load_manifest, read_as_genes, read_sequences, score_annotation, write_csv
    manifest = load_manifest(args.manifest.resolve())
    by_accession = {a["accession"]: a for a in manifest["assemblies"]}
    timings = {row["accession"]: row for row in csv.DictReader((args.results / "timings.tsv").open(), delimiter="\t")}
    args.out.mkdir(parents=True, exist_ok=False)
    provenance = {name: (args.results / name).read_text().strip() for name in
                  ("image.txt", "helixer_version.txt", "models.sha256", "gpu.txt") if (args.results / name).is_file()}
    rows = []
    for accession, lineage in sorted(lineages(manifest).items()):
        common = {"query": accession, "reference": None, "method": "Helixer", "helixer_lineage": lineage,
                  "ladder": next(p["ladder"] for p in manifest["pairs"] if p["query"] == accession), "left_out": None}
        gff = args.results / f"{accession}.gff3"
        timing = timings.get(accession, {})
        if not gff.is_file() or timing.get("exit_status", "1") != "0":
            rows.append({**common, "status": "failed", "reason": f"exit status {timing.get('exit_status', 'absent')}"})
            continue
        files = materialize(by_accession[accession], args.out)
        notes, warnings = [], []
        truth = read_as_genes(files["gff"], notes)
        predicted = read_as_genes(gff, warnings)
        rows.append({**common, "status": "completed", "seconds": float(timing["seconds"]), "warnings": warnings,
                     "truth_annotation_notes": notes, "gff_sha256": sha256(gff),
                     **score_annotation(predicted, truth, read_sequences(files["fasta"]), read_sequences(files["proteins"]))})
        shutil.rmtree(args.out / "inputs" / accession)
    write_csv(args.out / "helixer.csv", rows)
    (args.out / "helixer.json").write_text(json.dumps({"date": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                                       "provenance": provenance, "rows": rows}, indent=2) + "\n")
    print(args.out / "helixer.csv")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    b = commands.add_parser("build")
    b.add_argument("--manifest", type=Path, required=True)
    b.add_argument("--kit", type=Path, required=True)
    s = commands.add_parser("score")
    s.add_argument("--manifest", type=Path, required=True)
    s.add_argument("--results", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    build(args) if args.command == "build" else score(args)


if __name__ == "__main__":
    main()
