"""File and process boundaries shared by eukaryote reference and VCF jobs."""
from __future__ import annotations

import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
from contextlib import contextmanager
from pathlib import Path

from config import settings


def safe_path(value, root=None, *, exists=True):
    root = Path(root or settings.data_dir).resolve()
    path = Path(value).resolve()
    if not path.is_relative_to(root) or path == root:
        raise ValueError("Artifact path is outside its permitted data directory")
    if exists and not path.is_file():
        raise ValueError(f"Required file is missing: {path.name}")
    return path


def bundle_root():
    """Where new variant reference bundles and their downloaded inputs go:
    VARIANT_REFERENCE_DIR, else DATA_DIR/variant_references."""
    configured = settings.variant_reference_dir
    return Path(configured or Path(settings.data_dir) / "variant_references").resolve()


def bundle_roots():
    """Every directory a published bundle may live in: the current root, then the
    DATA_DIR default, which keeps the bundles built before VARIANT_REFERENCE_DIR
    was set. Their manifest paths are stored on the Rails records, so they stay."""
    return list(dict.fromkeys([bundle_root(), (Path(settings.data_dir) / "variant_references").resolve()]))


def prune_import_inputs(bundle_id):
    """Delete a published bundle's downloaded NCBI package and converted EVA
    catalogue, keeping the import's receipts and logs.

    Nothing reads them again: the bundle holds its own copies of the sequence,
    annotation, proteins, sequence report and catalogue, and a rebuild is a new
    bundle with a new import. Kept, they double the disk a bundle costs.
    VARIANT_REFERENCE_KEEP_INPUTS=1 keeps them. Returns the bytes removed."""
    if settings.variant_reference_keep_inputs:
        return 0
    removed, freed = [], 0
    for root in bundle_roots():
        directory = root / "inputs" / f"import_{int(bundle_id)}"
        for name in ("package", "eva"):
            target = directory / name
            if target.is_dir() and not target.is_symlink():
                freed += sum(path.stat().st_size for path in target.rglob("*") if path.is_file() and not path.is_symlink())
                shutil.rmtree(target)
                removed.append(str(target))
    if removed:
        write_json(Path(removed[0]).parent / "pruned.json",
                   {"removed": removed, "bytes": freed,
                    "reason": "published bundle holds its own copies (VARIANT_REFERENCE_KEEP_INPUTS keeps them)"})
    return freed


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_json(path):
    with open(path) as stream:
        return json.load(stream)


def write_json(path, value):
    with open(path, "w") as stream:
        json.dump(value, stream, sort_keys=True, separators=(",", ":"), allow_nan=False)


def text_input(path):
    with open(path, "rb") as stream:
        compressed = stream.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if compressed else open(path)


def copy_text(source, dest):
    with text_input(safe_path(source)) as src, open(dest, "w") as target:
        shutil.copyfileobj(src, target)


@contextmanager
def file_lock(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX)
        yield


def run_tool(args, work, name, output=None):
    """No shell; full logs stay on disk and errors name the failed stage."""
    command = [str(arg) for arg in args]
    log = work / f"{name}.log"
    with open(log, "wb") as errors, open(output or work / f"{name}.stdout", "wb") as out:
        try:
            subprocess.run(command, check=True, stdout=out, stderr=errors,
                           timeout=settings.eukaryote_tool_timeout)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
            raise ValueError(f"{name} failed; check the {name} tool log") from exc
    return {"command": command, "log": log.name}


def java_binary():
    """`JAVA_BIN` when set, else `java` from PATH.

    The service runs under systemd through `conda run -n euglid`, so its PATH is
    that env plus the system directories — and Java lives in the `snpeff` env
    SnpEff was installed into, the way VEP and CrossMap have their own envs and
    are reached by absolute path (VEP_PATH, CROSSMAP_PATH).
    """
    configured = settings.java_bin
    if configured:
        if not (Path(configured).is_file() and os.access(configured, os.X_OK)):
            raise ValueError("JAVA_BIN does not point to an executable Java")
        return str(configured)
    if not shutil.which("java"):
        raise ValueError("Java is not installed (set JAVA_BIN or put java on PATH)")
    return "java"


def java(tool):
    jar = getattr(settings, f"{tool}_jar")
    if not jar or not Path(jar).is_file():
        raise ValueError(f"{tool.upper()}_JAR is not configured with an installed tool")
    if not re.fullmatch(r"[1-9][0-9]*[mMgG]", settings.eukaryote_java_heap):
        raise ValueError("EUKARYOTE_JAVA_HEAP must be a size such as 4g")
    return [java_binary(), f"-Xmx{settings.eukaryote_java_heap}", "-jar", str(jar)]


def tool_versions(work):
    if not shutil.which("bcftools"):
        raise ValueError("bcftools is not installed")
    versions = {}
    for name, args in (("bcftools", ["bcftools", "--version"]), ("java", [java_binary(), "-version"]),
                       ("snpeff", java("snpeff") + ["-version"])):
        run_tool(args, work, f"version_{name}")
        lines = (work / f"version_{name}.stdout").read_text() + (work / f"version_{name}.log").read_text()
        versions[name] = lines.strip()[:500]
    versions["snpeff_sha256"] = sha256(settings.snpeff_jar)
    return versions
