"""Runs of homozygosity and uniparental disomy for a run's proband
(docs/VARIANT_PIPELINE.md, "Runs of homozygosity and UPD").

Two published tools, and nothing here calls a region itself:

- ``bcftools roh`` (Narasimhan et al., Bioinformatics 2016), an HMM over the
  proband's genotypes and population allele frequencies, for runs of
  homozygosity: long ones across the genome suggest related parents, and one
  long run alone can be isodisomy.
- ``upd`` (Clinical Genomics Stockholm, bioconda ``upd`` 0.1.1), for a trio:
  it reads the sites where the proband's genotype can only have come from one
  parent and joins runs of them into regions, maternal or paternal, isodisomy or
  heterodisomy.

Both read the same markers: the trio's biallelic SNVs that pass, on chr1-22 and
X, with gnomAD v4.1.1 genomes' allele frequency written in as ``GNOMAD_AF``
from the projected catalogs the annotation already reads. Without that catalog
bcftools roh falls back to its documented default frequency (``--AF-dflt
0.4``) and UPD, which needs frequencies to pick its markers, is skipped with
the reason.
"""
from __future__ import annotations

import os
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from config import settings

CONTIGS = [f"chr{n}" for n in range(1, 23)] + ["chrX"]
AF_TAG = "GNOMAD_AF"
GNOMAD_GLOB = "projected/gnomad/genomes/gnomad.genomes.*.sites.{contig}.vcf.bgz"
# Runs shorter than this are common in everyone and say nothing about the parents.
MIN_ROH = 1_000_000
# bcftools roh's documented setting for genotypes given as calls rather than likelihoods.
ROH_GT_PHRED = "30"
AF_DEFAULT = "0.4"
# upd's region thresholds. On the CEPH trio's genome (no UPD) its defaults (3
# sites, 1 kb) call 92 regions and 20 sites over 1 Mb still keeps one; 50 sites
# over 1 Mb keeps none, and keeps a planted maternal isodisomy of chr15 (26,613
# sites) and heterodisomy of chr7 (17,787) whole (VARIANT_PIPELINE.md).
UPD_MIN_SITES = int(os.getenv("UPD_MIN_SITES", "50"))
UPD_MIN_SIZE = int(os.getenv("UPD_MIN_SIZE", "1000000"))
UPD_MIN_GQ = "30"
UPD_MIN_AF = "0.05"
CANDIDATE_UPD = [
    "/apps/euglid/miniforge3/envs/upd/bin/upd",
    "/apps/euglid/miniconda3/envs/upd/bin/upd",
    "/home/ubuntu/miniconda3/envs/upd/bin/upd",
]
# GRCh38 chr1-22, the denominator of F_ROH.
AUTOSOMAL_LENGTH = 2_875_001_522


class HomozygosityFailed(RuntimeError):
    """A tool ran and did not finish."""


def upd_binary() -> str | None:
    override = os.getenv("UPD_BIN")
    if override:
        return override if os.path.isfile(override) else None
    return next((path for path in CANDIDATE_UPD if os.path.isfile(path)), None)


def gnomad_file(contig: str) -> Path | None:
    root = settings.variant_catalog_root
    if not root:
        return None
    found = sorted(Path(root).glob(GNOMAD_GLOB.format(contig=contig)))
    return found[-1] if found else None


def _run(command: list[str], **kwargs) -> subprocess.CompletedProcess:
    done = subprocess.run(command, capture_output=True, text=True, check=False, **kwargs)
    if done.returncode != 0:
        raise HomozygosityFailed(f"{Path(command[0]).name} {command[1] if len(command) > 1 else ''} failed: "
                                 f"{done.stderr.strip()[-400:]}")
    return done


def markers(source: Path, work_dir: Path, samples: list[str], threads: int = 8) -> tuple[Path, bool]:
    """The markers both tools read, at work_dir/markers.vcf.gz, and whether
    gnomAD frequencies are on them."""
    indexed = {line.split("\t")[0] for line in _run(["bcftools", "index", "-s", str(source)]).stdout.splitlines() if line}
    contigs = [contig for contig in CONTIGS if contig in indexed]
    with_af = all(gnomad_file(contig) for contig in contigs) and bool(contigs)
    parts_dir = work_dir / "markers"
    parts_dir.mkdir(parents=True, exist_ok=True)

    def part(contig: str) -> Path:
        out = parts_dir / f"{contig}.vcf.gz"
        sliced = parts_dir / f"{contig}.sliced.vcf.gz" if with_af else out
        _run(["bcftools", "view", "-r", contig, "-s", ",".join(samples), "-v", "snps", "-m2", "-M2",
              "-i", 'FILTER="PASS" || FILTER="."', "-Oz", "-o", str(sliced), str(source)])
        if with_af:
            # annotate reads a VCF source alongside an indexed target, not a stream.
            _run(["bcftools", "index", "-f", "-t", str(sliced)])
            _run(["bcftools", "annotate", "-a", str(gnomad_file(contig)), "-c", f"INFO/{AF_TAG}:=INFO/AF",
                  "-Oz", "-o", str(out), str(sliced)])
            sliced.unlink()
            Path(f"{sliced}.tbi").unlink(missing_ok=True)
        return out

    with ThreadPoolExecutor(max_workers=threads) as pool:
        parts = list(pool.map(part, contigs))
    out = work_dir / "markers.vcf.gz"
    _run(["bcftools", "concat", "--naive", "-o", str(out), *map(str, parts)])
    _run(["bcftools", "index", "-f", "-t", str(out)])
    for path in parts:
        path.unlink()
    parts_dir.rmdir()
    return out, with_af


def roh(marker_vcf: Path, proband: str, work_dir: Path, with_af: bool) -> dict:
    """bcftools roh's regions for the proband on chr1-22, those of MIN_ROH or
    more kept. chrX is left out: bcftools roh 1.21 crashes on it (a daughter's
    included, 2026-11-17), and F_ROH is an autosomal measure anyway."""
    out = work_dir / "roh.txt"
    frequency = ["--AF-tag", AF_TAG] if with_af else ["--AF-dflt", AF_DEFAULT]
    command = ["bcftools", "roh", *frequency, "-G", ROH_GT_PHRED, "-s", proband, "-t", "^chrX",
               "-O", "r", "-o", str(out), str(marker_vcf)]
    _run(command)
    regions = []
    for line in out.read_text().splitlines():
        fields = line.split("\t")
        # RG  sample  chromosome  start  end  length  markers  quality
        if fields[0] != "RG" or len(fields) < 8:
            continue
        length = int(fields[5])
        if length < MIN_ROH:
            continue
        regions.append({"chrom": fields[2], "start": int(fields[3]), "end": int(fields[4]), "length": length,
                        "markers": int(fields[6]), "quality": float(fields[7])})
    autosomal = sum(region["length"] for region in regions)
    longest = max(regions, key=lambda region: region["length"], default=None)
    return {"tool": "bcftools roh", "command": " ".join(command[:-1] + ["<markers>"]),
            "frequencies": f"gnomAD genomes ({AF_TAG})" if with_af else f"default {AF_DEFAULT}",
            "min_length": MIN_ROH, "regions": regions,
            "summary": {"regions": len(regions), "autosomal_mb": round(autosomal / 1e6, 1),
                        "f_roh": round(autosomal / AUTOSOMAL_LENGTH, 4),
                        "longest": longest and {k: longest[k] for k in ("chrom", "start", "end", "length")}}}


def upd(marker_vcf: Path, proband: str, mother: str, father: str, work_dir: Path) -> dict:
    """upd's regions for a trio (Clinical Genomics' upd, `regions`)."""
    binary = upd_binary()
    if not binary:
        return {"skipped": "the upd tool is not installed on this host (the `upd` conda env, or UPD_BIN)"}
    out = work_dir / "upd.bed"
    command = [binary, "--vcf", str(marker_vcf), "--proband", proband, "--mother", mother, "--father", father,
               "--af-tag", AF_TAG, "--min-af", UPD_MIN_AF, "--min-gq", UPD_MIN_GQ, "regions",
               "--min-sites", str(UPD_MIN_SITES), "--min-size", str(UPD_MIN_SIZE), "--out", str(out)]
    _run(command)
    regions = [parse_upd_line(line) for line in out.read_text().splitlines() if line and not line.startswith("#")]
    regions = [region for region in regions if region]
    return {"tool": "upd 0.1.1 (Clinical Genomics)", "min_sites": UPD_MIN_SITES, "min_size": UPD_MIN_SIZE,
            "min_gq": int(UPD_MIN_GQ), "min_af": float(UPD_MIN_AF), "regions": regions,
            "summary": {"regions": len(regions)}}


def parse_upd_line(line: str) -> dict | None:
    """One of upd's region lines: chrom, start, end, then key=value pairs
    (ORIGIN, TYPE, INF_SITES, SNPS, OPP_SITES, ...). Its TYPE says
    ISODISOMY/DELETION because a deletion of the other parent's copy looks the
    same in genotypes."""
    fields = line.split("\t")
    if len(fields) < 4:
        return None
    details = dict(item.split("=", 1) for item in fields[3].strip().split(";") if "=" in item)
    number = lambda key: int(details[key]) if details.get(key, "").isdigit() else None
    return {"chrom": fields[0], "start": int(fields[1]), "end": int(fields[2]),
            "origin": (details.get("ORIGIN") or "").lower() or None,
            "type": (details.get("TYPE") or "").lower() or None,
            "informative_sites": number("INF_SITES"), "snps": number("SNPS"),
            "opposing_sites": number("OPP_SITES")}


def run(source: Path, work_dir: Path, proband: str, mother: str | None, father: str | None) -> dict:
    """Both analyses for one run; UPD only with both parents."""
    started = time.monotonic()
    work_dir.mkdir(parents=True, exist_ok=True)
    samples = [name for name in (proband, mother, father) if name]
    marker_vcf, with_af = markers(source, work_dir, samples)
    result = {"roh": roh(marker_vcf, proband, work_dir, with_af)}
    if mother and father and with_af:
        result["upd"] = upd(marker_vcf, proband, mother, father, work_dir)
    elif mother and father:
        result["upd"] = {"skipped": "no gnomAD genome frequencies on this host, which upd needs to choose its markers"}
    else:
        result["upd"] = {"skipped": "UPD needs both parents in the run"}
    marker_vcf.unlink(missing_ok=True)
    Path(f"{marker_vcf}.tbi").unlink(missing_ok=True)
    result["seconds"] = round(time.monotonic() - started, 1)
    return result
