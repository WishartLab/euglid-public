"""Whether the samples of a run are related as the submitter said they are
(docs/VARIANT_PIPELINE.md, "The family check").

One published tool decides: somalier (Pedersen et al., Genome Med 2020). It
reads each sample's genotypes at ~17,000 common, well-behaved SNPs from its own
sites file and measures relatedness and IBS0 (sites where two samples share no
allele) for every pair. A parent and child share an allele at every site, so
their IBS0 is near zero and their relatedness near 0.5; an unrelated pair has
thousands of IBS0 sites and relatedness near 0. This module runs it and reads
its tables; judging each pair against the declared pedigree is Rails' (the
FamilyCheck service), next to the criteria that read the verdict.

Every de novo call rests on both parents being the proband's: a swapped sample,
or a father who is not the biological father, turns a paternally inherited
variant into a confident de novo, and PS2 into a strong criterion for it.
"""
from __future__ import annotations

import csv
import os
import shutil
import subprocess
import time
from pathlib import Path

from config import settings

CANDIDATE_SOMALIER = [
    "/apps/euglid/miniforge3/envs/somalier/bin/somalier",
    "/apps/euglid/miniconda3/envs/somalier/bin/somalier",
    "/home/ubuntu/miniconda3/envs/somalier/bin/somalier",
]
# somalier's own GRCh38 sites (release v0.2.15 notes, files/3412456), under the
# catalog root the annotation already reads.
SITES = "somalier/sites.hg38.vcf.gz"

PAIR_FIELDS = {
    "relatedness": float, "ibs0": int, "ibs2": int, "n": int,
    "x_ibs0": int, "x_ibs2": int, "expected_relatedness": float,
}
SAMPLE_FIELDS = {
    "n_het": int, "n_hom_alt": int, "n_hom_ref": int, "n_unknown": int,
    "X_n": int, "X_het": int, "X_hom_alt": int, "Y_n": int,
}
PED_SEX = {"male": "1", "female": "2"}


class RelatednessFailed(RuntimeError):
    """somalier ran and did not finish."""


def somalier_binary() -> str | None:
    override = os.getenv("SOMALIER_BIN")
    if override:
        return override if os.path.isfile(override) else None
    return next((path for path in CANDIDATE_SOMALIER if os.path.isfile(path)), None)


def sites_file() -> Path | None:
    root = settings.variant_catalog_root
    if not root:
        return None
    path = Path(root) / SITES
    return path if path.is_file() else None


def _run(command: list[str], cwd: Path) -> subprocess.CompletedProcess:
    done = subprocess.run(command, capture_output=True, text=True, check=False, cwd=cwd)
    if done.returncode != 0:
        raise RelatednessFailed(f"somalier {command[1]} failed: {done.stderr.strip()[-400:]}")
    return done


def write_ped(path: Path, samples: list[dict]) -> Path:
    """One family, as declared: the proband's row names the parents in the run.
    Sex is the run's (declared, else inferred), 0 when neither."""
    roles = {sample["role"]: sample["name"] for sample in samples if sample.get("role")}
    rows = []
    for sample in samples:
        father = roles.get("father", "0") if sample.get("role") == "proband" else "0"
        mother = roles.get("mother", "0") if sample.get("role") == "proband" else "0"
        sex = PED_SEX.get(str(sample.get("sex") or "").lower(), "0")
        rows.append("\t".join(["family", sample["name"], father, mother, sex, "0"]))
    path.write_text("\n".join(rows) + "\n")
    return path


def _table(path: Path, key_fields: dict, keep: tuple[str, ...]) -> list[dict]:
    with path.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        reader.fieldnames = [name.lstrip("#") for name in reader.fieldnames or []]
        out = []
        for row in reader:
            record = {name: row[name] for name in keep if name in row}
            for name, cast in key_fields.items():
                value = row.get(name)
                try:
                    record[name] = cast(value) if value not in (None, "", "NaN") else None
                except ValueError:
                    record[name] = None
            out.append(record)
        return out


def run(source: Path, work_dir: Path, samples: list[dict]) -> dict:
    """somalier extract over the run's VCF, then relate over the run's samples.

    `samples` is [{"name", "role", "sex"}] for the samples to compare, which
    must be columns of `source`. A host without somalier, its sites or the
    reference answers with {"skipped": reason}.
    """
    started = time.monotonic()
    binary = somalier_binary()
    if not binary:
        return {"skipped": "somalier is not installed on this host"}
    sites = sites_file()
    if not sites:
        return {"skipped": f"somalier's sites file is not under the catalog root ({SITES})"}
    reference = settings.reference_fasta_path
    if not reference or not Path(reference).is_file():
        return {"skipped": "no GRCh38 reference FASTA on this host, which somalier extract needs"}
    if len(samples) < 2:
        return {"skipped": "relatedness needs at least two samples"}

    work_dir.mkdir(parents=True, exist_ok=True)
    extracted = work_dir / "extracted"
    shutil.rmtree(extracted, ignore_errors=True)
    extract = _run([binary, "extract", "-d", str(extracted), "--sites", str(sites), "-f", str(reference),
                    str(source)], cwd=work_dir)
    files = [extracted / f"{sample['name']}.somalier" for sample in samples]
    missing = [path.stem for path in files if not path.is_file()]
    if missing:
        raise RelatednessFailed(f"somalier extract wrote nothing for {', '.join(missing)}: not samples of {source.name}")

    ped = write_ped(work_dir / "family.ped", samples)
    prefix = work_dir / "relate"
    _run([binary, "relate", "--ped", str(ped), "-o", str(prefix), *map(str, files)], cwd=work_dir)

    said = (extract.stdout + extract.stderr).splitlines()
    return {
        "pairs": _table(Path(f"{prefix}.pairs.tsv"), PAIR_FIELDS, ("sample_a", "sample_b")),
        "samples": _table(Path(f"{prefix}.samples.tsv"), SAMPLE_FIELDS, ("sample_id",)),
        "sites": str(sites.name),
        "version": next((line.split(":", 1)[1].strip() for line in said if "somalier version" in line), None),
        "seconds": round(time.monotonic() - started, 1),
    }
