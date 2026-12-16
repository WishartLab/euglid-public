"""Whether the reads support a de novo call (docs/VARIANT_PIPELINE.md, "The de
novo gate").

A de novo label says that the child carries an allele both parents are called
without. Whether the reads back that up is a separate question, which one
published tool answers: slivar (Pedersen et al., npj Genomic Medicine 2021),
with the rare-disease functions from its own release (tools/slivar/, v0.3.1,
unchanged). Its `denovo()` asks of a heterozygous child that
- every one of the three has GQ of at least 20 and at least 6 reads;
- the child's allele balance is 0.2 to 0.8;
- each parent is called homozygous reference with allele balance below 0.02;
- the parents carry fewer than 2 alt reads between them.
`x_denovo()` asks the same of a son's X, with GQ 10 and allele balance above 0.3.

The rows it is asked about are found first with bcftools: the child carries an
alt allele and both parents are 0/0, which every record either function can
pass satisfies, so slivar reads thousands of records rather than millions and
gives the same answer. The records that pass go to a table; labelling the run's
rows from it is Rails' (DenovoGateRunAnnotator).

A trio of gVCFs is merged with `bcftools merge --gvcf` (pipelines/vcf_normalize.py),
and a parent whose genotype there comes from a reference block has no AD: the
block holds its depth (DP, MIN_DP) and quality, not allele depths. slivar reads
a missing AD as no reads, so every de novo call in such a run would fail. GATK's
GenotypeGVCFs, joint-genotyping the same blocks, writes that genotype's AD as
(MIN_DP, 0) and its DP as MIN_DP (checked on the GIAB trio's chr20 gVCFs,
2026-12-07), so the candidates are given GATK's reading before slivar sees them,
and the receipt counts the calls read that way.
"""
from __future__ import annotations

import gzip
import hashlib
import os
import re
import subprocess
import time
from pathlib import Path

from tools.relatedness import write_ped

CANDIDATE_SLIVAR = [
    "/apps/euglid/miniforge3/envs/slivar/bin/slivar",
    "/apps/euglid/miniconda3/envs/slivar/bin/slivar",
    "/home/ubuntu/miniconda3/envs/slivar/bin/slivar",
]
SLIVAR_RELEASE = "v0.3.1"
FUNCTIONS = Path(__file__).resolve().parent / "slivar" / "slivar-functions.js"
FUNCTIONS_SHA256 = "6aa68e64ed798499d3f764c885aeea610ada9c1b189179084604a2d52d1c5b2b"
# slivar's own expressions for its functions (its rare-disease wiki), without
# the gnomAD clause: frequency is the cascade's, not the label's.
EXPRESSIONS = {
    "denovo": "denovo(kid, mom, dad)",
    "x_denovo": "(variant.CHROM == 'X' || variant.CHROM == 'chrX') && x_denovo(kid, mom, dad)",
}
# Columns ordered child, mother, father by the `view -s` before it.
CANDIDATES = 'ALT!~"<" && GT[0]="alt" && GT[1]="RR" && GT[2]="RR"'
TABLE = "denovo_gate.tsv"
HOM_REF = {"0/0", "0|0", "0"}
COLUMNS = ("chrom", "pos", "ref", "alt", "denovo", "x_denovo")


class DenovoGateFailed(RuntimeError):
    """bcftools or slivar ran and did not finish, or the functions file is not the pinned one."""


def slivar_binary() -> str | None:
    override = os.getenv("SLIVAR_BIN")
    if override:
        return override if os.path.isfile(override) else None
    return next((path for path in CANDIDATE_SLIVAR if os.path.isfile(path)), None)


def functions_config(path: Path = FUNCTIONS) -> dict:
    """The thresholds the functions file declares (`var config = {...}`), for
    the receipt and for the reasons the results page gives."""
    match = re.search(r"var\s+config\s*=\s*\{([^}]*)\}", path.read_text())
    config = {}
    for pair in (match.group(1).split(",") if match else []):
        key, _, value = pair.partition(":")
        try:
            number = float(value)
        except ValueError:
            continue
        config[key.strip()] = int(number) if number.is_integer() else number
    return config


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run(command: list[str]) -> subprocess.CompletedProcess:
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise DenovoGateFailed(f"{Path(command[0]).name} {command[1]} failed: {done.stderr.strip()[-400:]}")
    return done


def _pipe(first: list[str], second: list[str]) -> None:
    upstream = subprocess.Popen(first, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    downstream = subprocess.run(second, stdin=upstream.stdout, capture_output=True, text=True, check=False)
    upstream.stdout.close()
    upstream_err = upstream.stderr.read().decode(errors="replace")
    upstream.wait()
    if upstream.returncode != 0:
        raise DenovoGateFailed(f"bcftools view failed: {upstream_err.strip()[-400:]}")
    if downstream.returncode != 0:
        raise DenovoGateFailed(f"bcftools view failed: {downstream.stderr.strip()[-400:]}")


def reference_block_ad(source: Path, out: Path, parents: tuple[int, ...] = (1, 2)) -> int:
    """GATK GenotypeGVCFs' reading of a reference block, for the parents' columns
    (child, mother, father order): a homozygous-reference genotype without AD
    gets AD (MIN_DP, 0, ...) and DP MIN_DP, or DP's value where MIN_DP is
    missing. Calls with allele depths are left as they are. Writes plain VCF to
    `out` and returns how many calls were given depths."""
    filled = 0
    with gzip.open(source, "rt") as inp, out.open("w") as dst:
        for line in inp:
            if line.startswith("#"):
                dst.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            keys = cols[8].split(":")
            alts = len(cols[4].split(","))
            changed = False
            for offset in parents:
                column = 9 + offset
                if column >= len(cols):
                    continue
                values = dict(zip(keys, cols[column].split(":")))
                if values.get("GT") not in HOM_REF:
                    continue
                if any(part not in ("", ".") for part in values.get("AD", ".").split(",")):
                    continue
                depth = next((values[key] for key in ("MIN_DP", "DP") if values.get(key, ".").isdigit()), None)
                if depth is None:
                    continue
                values["AD"] = ",".join([depth] + ["0"] * alts)
                values["DP"] = depth
                if "AD" not in keys:
                    keys = keys + ["AD"]
                if "DP" not in keys:
                    keys = keys + ["DP"]
                cols[column] = ":".join(values.get(key, ".") for key in keys)
                filled += 1
                changed = True
            if changed:
                # A key added for one sample is "." for the others.
                cols[8] = ":".join(keys)
                for column in range(9, len(cols)):
                    present = cols[column].split(":")
                    cols[column] = ":".join(present + ["."] * (len(keys) - len(present)))
            dst.write("\t".join(cols) + "\n")
    return filled


def _version(binary: str) -> str | None:
    done = subprocess.run([binary], capture_output=True, text=True, check=False)
    found = re.search(r"slivar version:\s*(\S+)", done.stdout + done.stderr)
    return found.group(1) if found else None


def run(source: Path, work_dir: Path, samples: list[dict]) -> dict:
    """slivar's de novo test over the run's VCF for its trio.

    `samples` is [{"name", "role", "sex"}], with the proband and both parents
    among them. A host without slivar, or a run without both parents, answers
    with {"skipped": reason}.
    """
    started = time.monotonic()
    binary = slivar_binary()
    if not binary:
        return {"skipped": "slivar is not installed on this host"}
    by_role = {sample.get("role"): sample for sample in samples if sample.get("role")}
    trio = [by_role.get(role) for role in ("proband", "mother", "father")]
    if not all(trio):
        return {"skipped": "the de novo test needs the proband and both parents"}
    if _sha256(FUNCTIONS) != FUNCTIONS_SHA256:
        raise DenovoGateFailed(f"{FUNCTIONS.name} is not slivar {SLIVAR_RELEASE}'s (sha256 differs); "
                               "see tools/slivar/README.md")

    work_dir.mkdir(parents=True, exist_ok=True)
    ped = write_ped(work_dir / "family.ped", trio)
    names = ",".join(sample["name"] for sample in trio)
    candidates = work_dir / "candidates.vcf.gz"
    threads = str(min(8, os.cpu_count() or 1))
    # Subset first, so GT[0..2] in the expression are child, mother, father.
    _pipe(["bcftools", "view", "--threads", threads, "-s", names, "-Ou", str(source)],
          ["bcftools", "view", "-i", CANDIDATES, "-Oz", "-o", str(candidates), "-"])

    readable = work_dir / "candidates.read.vcf"
    filled = reference_block_ad(candidates, readable)

    passing = work_dir / "passing.vcf"
    trios = [arg for name, expression in EXPRESSIONS.items() for arg in ("--trio", f"{name}:{expression}")]
    done = _run([binary, "expr", "--vcf", str(readable), "--ped", str(ped), "--js", str(FUNCTIONS),
                 *trios, "--pass-only", "-o", str(passing)])
    said = done.stdout + done.stderr
    counted = re.search(r"evaluated (\d+) total variants and wrote (\d+) variants", said)

    table = work_dir / TABLE
    query = _run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/denovo\t%INFO/x_denovo\n",
                  str(passing)])
    table.write_text("#" + "\t".join(COLUMNS) + "\n" + query.stdout)

    return {
        "passing_path": str(table),
        "candidates": int(counted.group(1)) if counted else None,
        "passed": int(counted.group(2)) if counted else sum(1 for _ in query.stdout.splitlines()),
        "reference_block_calls": filled,
        "version": _version(binary),
        "functions": {"file": f"slivar {SLIVAR_RELEASE} js/{FUNCTIONS.name}", "sha256": FUNCTIONS_SHA256},
        "config": functions_config(),
        "expressions": EXPRESSIONS,
        "seconds": round(time.monotonic() - started, 1),
    }
