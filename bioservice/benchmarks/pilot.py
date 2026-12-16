"""Download the pinned small public corpus and regenerate the pilot tables/figure.

python benchmarks/pilot.py --out ../data/benchmarks/fungal-pilot --baselines
NCBI annotation revisions must match the checked-in input checksums.
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from benchmarks.accuracy import load_manifest
from services.run_receipt import sha256_file


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--baselines", action="store_true")
    args = parser.parse_args()
    path = Path(__file__).parent / "corpora/fungal_pilot.json"
    corpus = json.loads(path.read_text())
    with tempfile.TemporaryDirectory(prefix="euglid-accuracy-corpus-") as temporary:
        scratch = Path(temporary)
        for assembly in corpus["assemblies"]:
            descriptors = assembly["files"]
            if all((path.parent / d["path"]).is_file() and sha256_file(path.parent / d["path"]) == d["sha256"] for d in descriptors.values()):
                continue
            package = scratch / "package.zip"
            subprocess.run(["datasets", "download", "genome", "accession", assembly["accession"],
                            "--include", "genome,gff3,protein", "--filename", str(package), "--no-progressbar"], check=True)
            with zipfile.ZipFile(package) as archive:
                prefix = f"ncbi_dataset/data/{assembly['accession']}/"
                for key, descriptor in descriptors.items():
                    filename = {"gff": "genomic.gff", "proteins": "protein.faa"}.get(key)
                    member = next(name for name in archive.namelist() if name.startswith(prefix) and
                                  (name.endswith(filename) if filename else name.endswith("_genomic.fna")))
                    staged = scratch / key
                    with archive.open(member) as source, staged.open("wb") as destination:
                        shutil.copyfileobj(source, destination)
                    if sha256_file(staged) != descriptor["sha256"]:
                        raise ValueError(f"NCBI input changed: {assembly['accession']} {key}; review and repin the corpus")
                    destination = (path.parent / descriptor["path"]).resolve()
                    destination.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(staged, destination)
    load_manifest(path.resolve())
    command = [sys.executable, str(Path(__file__).parent / "accuracy.py"), "--manifest", str(path),
               "--out", str(args.out), "--threads", str(args.threads)]
    if args.baselines:
        command.append("--baselines")
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
