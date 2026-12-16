"""Download a transfer-ladder corpus from NCBI, pin every file by SHA-256 and
write the accuracy benchmark's manifest (docs/FASTA_PIPELINE.md, "Scientific
accuracy benchmarks").

From bioservice/:
    python benchmarks/build_corpus.py --spec benchmarks/corpora/transfer_ladders.json \\
        --corpus /data/benchmarks/corpus --manifest /data/benchmarks/ladders.json

Each assembly's genome, GFF3 annotation and proteins come from one NCBI
Datasets package (`datasets download genome accession`), so the files agree
with each other. A file already downloaded is kept and re-hashed, so an
interrupted build resumes. Needs the `datasets` CLI on PATH.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile

FILES = {"fasta": ("genomic.fna", "_genomic.fna"), "gff": ("genomic.gff", "genomic.gff"),
         "proteins": ("protein.faa", "protein.faa")}


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while block := handle.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def datasets(*args):
    command = ["datasets", *args]
    if os.environ.get("NCBI_API_KEY"):
        command += ["--api-key", os.environ["NCBI_API_KEY"]]
    return subprocess.run(command, capture_output=True, text=True, check=True).stdout


def fetch(accession, corpus):
    """The assembly's NCBI summary, and its three files under corpus/<accession>/."""
    report = json.loads(datasets("summary", "genome", "accession", accession, "--as-json-lines").splitlines()[0])
    directory = corpus / accession
    directory.mkdir(parents=True, exist_ok=True)
    targets = {key: directory / name for key, (name, _suffix) in FILES.items()}
    if not all(path.is_file() and path.stat().st_size for path in targets.values()):
        with tempfile.TemporaryDirectory(dir=corpus) as scratch:
            package = Path(scratch) / "package.zip"
            datasets("download", "genome", "accession", accession, "--include", "genome,gff3,protein",
                     "--filename", str(package), "--no-progressbar")
            with zipfile.ZipFile(package) as archive:
                prefix = f"ncbi_dataset/data/{accession}/"
                for key, target in targets.items():
                    suffix = FILES[key][1]
                    member = next((n for n in archive.namelist() if n.startswith(prefix) and n.endswith(suffix)), None)
                    if member is None:
                        raise ValueError(f"{accession}: the NCBI package has no {suffix}")
                    partial = target.with_suffix(target.suffix + ".partial")
                    with archive.open(member) as source, partial.open("wb") as destination:
                        while block := source.read(1 << 20):
                            destination.write(block)
                    partial.replace(target)
    return report, {key: (path, sha256(path)) for key, path in targets.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", type=Path, required=True)
    parser.add_argument("--corpus", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    spec = json.loads(args.spec.read_text())
    args.corpus.mkdir(parents=True, exist_ok=True)
    manifest_dir = args.manifest.resolve().parent

    pairs = [{"ladder": ladder["query"], "query": ladder["query"], "reference": rung["reference"],
              "left_out": rung["left_out"]} for ladder in spec["ladders"] for rung in ladder["rungs"]]
    pairs += [{"ladder": pair["reference"], "query": pair["query"], "reference": pair["reference"],
               "left_out": "assembly"} for pair in spec["same_species"]]
    queries = {pair["query"] for pair in pairs}
    references = {pair["reference"] for pair in pairs}
    lineages = {ladder["query"]: ladder.get("helixer_lineage") for ladder in spec["ladders"]}
    accessions = sorted(queries | references)

    with ThreadPoolExecutor(max(1, args.workers)) as pool:
        fetched = dict(zip(accessions, pool.map(lambda accession: fetch(accession, args.corpus), accessions)))

    assemblies = []
    for accession in accessions:
        report, files = fetched[accession]
        annotation = report.get("annotation_info") or {}
        release = " ".join(filter(None, [annotation.get("name"), annotation.get("provider"), annotation.get("release_date")]))
        role = "both" if accession in queries and accession in references else "query" if accession in queries else "reference"
        assemblies.append({
            "accession": accession, "role": role,
            "source_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{accession}/",
            "annotation_release": release or "none",
            "taxonomy": spec["taxonomy"][accession],
            "helixer_lineage": lineages.get(accession),
            "paired_accession": report.get("paired_accession"),
            "assembly_level": (report.get("assembly_info") or {}).get("assembly_level"),
            "assembly_name": (report.get("assembly_info") or {}).get("assembly_name"),
            "files": {key: {"path": os.path.relpath(path, manifest_dir), "sha256": digest}
                      for key, (path, digest) in files.items()},
        })
        print(accession, role, release, flush=True)

    manifest = {
        "schema_version": 1, "kind": "ladder", "title": spec["title"], "selection": spec["selection"],
        "limitations": [
            "Truth is each query's own RefSeq annotation, which NCBI built partly from protein evidence; this favours "
            "homology methods slightly, most at short distances.",
            "Leave-one-out queries are references in EUGLID's catalogue: the ladders describe uploads from taxa near the "
            "collection, at the distances the collection offers.",
            "Reference genes come from the reference GFF3 parsed by the harness, not from EUGLID's database export.",
            "Helixer, a de novo predictor, is an external baseline run on a separate GPU host; it is not part of EUGLID.",
        ],
        "assemblies": assemblies, "pairs": pairs,
    }
    args.manifest.write_text(json.dumps(manifest, indent=2) + "\n")
    print("manifest", args.manifest, len(assemblies), "assemblies,", len(pairs), "pairs")


if __name__ == "__main__":
    main()
