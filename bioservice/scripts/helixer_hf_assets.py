"""Put what Helixer's Hugging Face Jobs run into the private bucket
(docs/DEPLOYMENT.md, "Helixer on Hugging Face Jobs").

    conda run -n euglid python scripts/helixer_hf_assets.py --wrapper <path to the lab's helixer_parallel.py>

Run from bioservice/ with HF_TOKEN and HELIXER_HF_NAMESPACE set (shared/.env).
It creates the bucket (private) when it does not exist, uploads the lab's
script after checking it against HELIXER_HF_WRAPPER_SHA256, and starts a small
CPU Job that downloads Helixer's four lineage models from Zenodo into the
bucket. That Job checks each model against the SHA-256 pinned in
tools/helixer.py and fails on any difference, so nothing else lands where a
prediction would run it. Run again, it replaces only what is missing (or, with
--wrapper, the script). It ends by printing what the bucket holds.
"""
from __future__ import annotations

import argparse
import hashlib
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from config import settings  # noqa: E402
from tools import helixer  # noqa: E402

FETCH_IMAGE = "python:3.12-slim"


def fetch_script(missing: dict[str, str]) -> str:
    """Python run inside the CPU Job: download each model, check it, copy it in."""
    return f"""
import hashlib, shutil, sys, urllib.request
for name, want in {missing!r}.items():
    tmp = "/tmp/" + name
    request = urllib.request.Request({helixer.MODEL_SOURCE!r}.format(name=name),
                                     headers={{"User-Agent": "euglid-helixer-assets"}})
    with urllib.request.urlopen(request, timeout=900) as response, open(tmp, "wb") as out:
        shutil.copyfileobj(response, out)
    found = hashlib.sha256(open(tmp, "rb").read()).hexdigest()
    if found != want:
        sys.exit(f"{{name}}: SHA-256 {{found}}, not the pinned {{want}}")
    shutil.copy(tmp, "/assets/models/" + name)
    print(name, found, flush=True)
"""


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--wrapper", type=Path, help="the lab's helixer_parallel.py, to upload")
    args = parser.parse_args()
    try:
        helixer.check("fungi")
    except helixer.Unavailable as exc:
        sys.exit(str(exc))
    api, bucket = helixer._api(), helixer.bucket()
    print(f"Bucket {bucket}:", api.create_bucket(bucket, private=True, exist_ok=True))
    if args.wrapper:
        found = hashlib.sha256(args.wrapper.read_bytes()).hexdigest()
        if found != settings.helixer_hf_wrapper_sha256:
            sys.exit(f"{args.wrapper} has SHA-256 {found}, not HELIXER_HF_WRAPPER_SHA256 "
                     f"({settings.helixer_hf_wrapper_sha256}); nothing was uploaded")
        api.batch_bucket_files(bucket, add=[(str(args.wrapper), f"assets/{helixer.WRAPPER}")])
        print(f"Uploaded {args.wrapper} as assets/{helixer.WRAPPER}")
    present = {item.path for item in api.list_bucket_tree(bucket, prefix="assets", recursive=True)}
    missing = {name: sha256 for name, sha256 in helixer.MODELS.values() if f"assets/models/{name}" not in present}
    if missing:
        job = api.run_job(image=FETCH_IMAGE, command=["python", "-c", fetch_script(missing)], flavor="cpu-basic",
                          timeout="1h", namespace=helixer.namespace(), name="euglid-helixer-assets",
                          labels={"app": "euglid-helixer-assets"},
                          volumes=[helixer._volume(type="bucket", source=bucket, mount_path="/assets", path="assets",
                                                   read_only=False)])
        print(f"Fetching {len(missing)} models in Job {job.id} ...")
        while (stage := helixer._stage(api.inspect_job(job_id=job.id, namespace=helixer.namespace()))) \
                not in helixer.FINISHED:
            time.sleep(10)
        for line in api.fetch_job_logs(job_id=job.id, namespace=helixer.namespace()):
            print("  ", line)
        if stage != "COMPLETED":
            sys.exit(f"The model Job ended {stage.lower()}")
    for item in api.list_bucket_tree(bucket, prefix="assets", recursive=True):
        print(f"{item.path}\t{getattr(item, 'size', '')}")
    if f"assets/{helixer.WRAPPER}" not in {item.path for item in api.list_bucket_tree(bucket, prefix="assets",
                                                                                     recursive=True)}:
        print(f"The lab's {helixer.WRAPPER} is not in the bucket yet: run again with --wrapper <path>")


if __name__ == "__main__":
    main()
