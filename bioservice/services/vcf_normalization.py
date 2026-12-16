"""The `bcftools norm` command line shared by both VCF pipelines.

Human uploads (pipelines.vcf_normalize) and other-eukaryote uploads
(pipelines.eukaryote_vcf) normalize with the same flags. They are built here so
the two cannot drift into normalizing differently. What each flag is for:

  -m -any        Split multi-allelics. Left-alignment is only correct per-allele,
                 so this has to happen first.
  -c e -f REF    Check every REF against the reference and *exit* on a mismatch.
                 A file whose REF alleles disagree with the reference is not a file
                 whose annotations mean anything.
  --keep-sum AD  Keep AD summing to the original depth across the split rows.
                 Without it bcftools drops the other ALTs' support: on a 1/2 call
                 with AD=5,30,25, VAF 0.500 becomes 0.857, and the published cascade
                 filters `vaf >= 0.25`.
  --old-rec-tag  Carry the pre-split record in INFO, so `multi_allelic` and
                 `original_key` survive the split.

Composition is version-aware because hosts do not agree on a bcftools: a missing
flag degrades with a recorded reason instead of failing the run with
"unrecognized option".
"""
from __future__ import annotations

import functools
import gzip
import os
import re
import subprocess

# `--old-rec-tag` landed in bcftools 1.16, `--keep-sum` in 1.12.
OLD_REC_SINCE = (1, 16)
KEEP_SUM_SINCE = (1, 12)


@functools.lru_cache(maxsize=1)
def bcftools_version() -> tuple[int, int] | None:
    """bcftools' own version as (major, minor), or None if it cannot be read."""
    try:
        out = subprocess.run(["bcftools", "--version"], capture_output=True, text=True,
                             check=False).stdout
    except OSError:
        return None
    match = re.match(r"bcftools\s+(\d+)\.(\d+)", out)
    return (int(match[1]), int(match[2])) if match else None


def bcftools_at_least(major: int, minor: int) -> bool:
    version = bcftools_version()
    return version is not None and version >= (major, minor)


def version_label() -> str:
    version = bcftools_version()
    return ".".join(map(str, version)) if version else "version unreadable"


def default_threads() -> int:
    """BCFTOOLS_THREADS, else all but two cores, clamped to 1..16."""
    configured = os.environ.get("BCFTOOLS_THREADS")
    threads = int(configured) if configured else max((os.cpu_count() or 1) - 2, 1)
    return min(max(threads, 1), 16)


def header_lines(path):
    """Yield a VCF's `##` header lines, plain or gzip/BGZF, stopping at #CHROM."""
    opener = gzip.open if str(path).endswith((".gz", ".bgz", ".gzip")) else open
    with opener(path, "rt", errors="replace") as stream:
        for line in stream:
            if line.startswith("#CHROM"):
                return
            yield line


def declares_ad(path) -> bool:
    """Does the header declare an AD FORMAT field?

    Read from the header rather than probed by running bcftools, because bcftools
    exits with "--keep-sum-ad requested but the tag AD is not present" when it is
    not. Unreadable here means unreadable in a moment when bcftools opens it; that
    is the error that should surface, with its own message.
    """
    try:
        return any(line.startswith("##FORMAT=<ID=AD,") for line in header_lines(path))
    except (OSError, EOFError):
        return False


def norm_args(*, reference, old_rec_tag: str, threads: int | None = None, source=None,
              has_ad: bool | None = None) -> tuple[list[str], list[str]]:
    """The `bcftools norm` argv and notes naming any flag withheld and its cost.

    `has_ad` overrides reading the header, for a caller that already knows. A
    site-only VCF has no AD and needs no AD arithmetic, so withholding
    --keep-sum there costs nothing and is not reported.
    """
    argv = ["bcftools", "norm", "-m", "-any"]
    notes = []

    if reference:
        argv += ["-c", "e", "-f", str(reference)]

    if has_ad is None:
        has_ad = source is None or declares_ad(source)
    if has_ad and bcftools_at_least(*KEEP_SUM_SINCE):
        argv += ["--keep-sum", "AD"]
    elif has_ad:
        notes.append(f"--keep-sum AD unavailable (bcftools {version_label()}); AD on a split "
                     "multi-allelic row loses the other alleles' support and VAF is overstated")

    if bcftools_at_least(*OLD_REC_SINCE):
        argv += ["--old-rec-tag", old_rec_tag]
    else:
        notes.append(f"--old-rec-tag unavailable (bcftools {version_label()}); multi_allelic "
                     "cannot be recovered after the split and is left unset rather than false")

    if threads:
        argv += ["--threads", str(threads)]
    return argv, notes
