"""BCFtools/liftover (Genovese et al., Bioinformatics 2024), for GRCh37 uploads.

The plugin comes from bioconda's ``bcftools-liftover-plugin``, which is built for
bcftools 1.22. The ``euglid`` env pins bcftools 1.21 for normalization, so the
plugin lives in its own ``liftover`` env with its own bcftools, the way VEP,
SnpEff and compleasm have theirs (DEPLOYMENT.md). Only the liftover step runs
that bcftools; everything after it runs the ``euglid`` env's.

Why this tool rather than CrossMap, which EUGLID used before: it extends alleles
against the source reference until they are unambiguous, so where GRCh38's base
is the variant's ALT it swaps REF and ALT and fixes the genotype, where CrossMap
drops the record. On GIAB HG002's GRCh37 benchmark, chr20 (2026-11-13), it
reproduced 98.88% of GIAB's own GRCh38 calls with the same genotype; CrossMap
0.7.3 reproduced 91.23% and dropped 6,301 records as REF==ALT.

It needs the FASTA the upload was called against, and the plugin matches the
file's contig names to that FASTA's, so there are two: the 1000 Genomes
``human_g1k_v37`` for files that write ``1`` and ``MT``, and UCSC's ``hg19.fa``
for files that write ``chr1`` and ``chrM`` (hg19's chrM is a different
mitochondrial sequence, 16,571 bp, which UCSC's chain maps). Then GRCh38 (this
host's REFERENCE_FASTA_PATH) and UCSC's hg19ToHg38 chain.
"""
from __future__ import annotations

import gzip
import os
import re
import subprocess
from dataclasses import dataclass
from pathlib import Path

from config import settings

# Checked in order; LIFTOVER_BCFTOOLS overrides all of them.
CANDIDATE_BINARIES = [
    "/apps/euglid/miniforge3/envs/liftover/bin/bcftools",
    "/apps/euglid/miniconda3/envs/liftover/bin/bcftools",
    "/home/ubuntu/miniconda3/envs/liftover/bin/bcftools",
]
B37_FASTA = Path("liftover") / "GRCh37" / "human_g1k_v37.fasta"
HG19_FASTA = Path("liftover") / "hg19" / "hg19.fa"
CHAIN = Path("chains") / "hg19ToHg38.over.chain.gz"
# Where a lifted record sat in GRCh37 (`+liftover --write-src`). Rails reads
# them from run_variants.extra (VariantRows#source_position).
SOURCE_POSITION_TAGS = ("SRC_CHROM", "SRC_POS")
SOURCE_ALLELES_TAG = "SRC_REF_ALT"


class LiftoverUnavailable(Exception):
    """This host cannot lift: the tool, a source FASTA or the chain is missing."""


@dataclass(frozen=True)
class Liftover:
    bcftools: str
    b37_fasta: str
    hg19_fasta: str
    target_fasta: str
    chain: str

    def source_fasta_for(self, path) -> str:
        """The GRCh37 FASTA whose contig names the file uses."""
        chr_names = uses_chr_names(Path(path))
        fasta = self.hg19_fasta if chr_names else self.b37_fasta
        if not _usable_fasta(fasta):
            style = "chr1 (UCSC hg19)" if chr_names else "1 (GRCh37, b37)"
            variable = "HG19_FASTA_PATH" if chr_names else "GRCH37_FASTA_PATH"
            raise LiftoverUnavailable(
                f"this file names its contigs like {style}, and the GRCh37 FASTA for that naming is "
                f"not on the bioservice host ({fasta}, or {variable}). docs/DEPLOYMENT.md describes "
                "how to provision it.")
        return fasta

    def stages(self, source: Path, reject: Path) -> list[list[str]]:
        """Lift ``source`` to uncompressed VCF on stdout, writing the records it
        cannot place, each with its reason in FILTER, to ``reject``.

        The plugin refuses a REF that disagrees with the GRCh37 FASTA, and DRAGEN
        writes `N` as the padding base of every copy-number record, so those `N`s
        are filled from the FASTA first (`+fill-from-fasta -i 'REF="N"'`). Only
        those: any other mismatch still stops the liftover, as it should.

        Each lifted record keeps where it sat in GRCh37 (`--write-src`:
        INFO/SRC_CHROM and SRC_POS), because the submitter's reads are aligned
        to GRCh37 and the read view opens them there. The plugin's third tag,
        SRC_REF_ALT, is dropped: the reads show the alleles, and the ingest keeps
        every INFO key on every row, which for a whole-genome trio is millions
        of rows.
        """
        fasta = self.source_fasta_for(source)
        return [["bcftools", "+fill-from-fasta", "--no-version", "-Ov", str(source), "--",
                 "-c", "REF", "-f", fasta, "-i", 'REF="N"'],
                [self.bcftools, "+liftover", "--no-version", "-Ov", "-", "--",
                 "-s", fasta, "-f", self.target_fasta, "-c", self.chain,
                 "--reject", str(reject), "-O", "z", "--write-reject", "--write-src"],
                ["bcftools", "annotate", "--no-version", "-x", f"INFO/{SOURCE_ALLELES_TAG}", "-Ov", "-"]]

    def receipt(self) -> dict:
        return {"tool": "BCFtools/liftover", "plugin": plugin_version(self.bcftools),
                "bcftools": bcftools_label(self.bcftools), "chain": self.chain,
                "target_fasta": self.target_fasta, "source_position_tags": list(SOURCE_POSITION_TAGS)}


def bcftools_binary() -> str | None:
    # os.path.isfile, not Path.is_file: another user's home (the dev candidate)
    # is unreadable here, and Path.is_file raises on that.
    override = os.getenv("LIFTOVER_BCFTOOLS")
    if override:
        return override if os.path.isfile(override) else None
    for path in CANDIDATE_BINARIES:
        if os.path.isfile(path):
            return path
    return None


def _under_catalogs(variable: str, relative: Path) -> Path | None:
    override = os.getenv(variable)
    if override:
        return Path(override)
    root = settings.variant_catalog_root
    return Path(root) / relative if root else None


def resolve(target_fasta: str | None) -> Liftover:
    """Everything a liftover needs on this host, or LiftoverUnavailable naming
    each missing piece. The two GRCh37 FASTAs are checked when a file needs one,
    since a host may hold only the one its submitters use."""
    missing = []
    binary = bcftools_binary()
    if not binary:
        missing.append("bcftools with the liftover plugin (the `liftover` conda env, or "
                       "LIFTOVER_BCFTOOLS)")
    elif not _has_plugin(binary):
        missing.append(f"the liftover plugin for {binary} (bioconda bcftools-liftover-plugin)")
    chain = _under_catalogs("LIFTOVER_CHAIN_PATH", CHAIN)
    if chain is None or not chain.exists():
        missing.append(f"the hg19ToHg38 chain ({chain or 'LIFTOVER_CHAIN_PATH'})")
    if not target_fasta:
        missing.append("the GRCh38 reference FASTA (REFERENCE_FASTA_PATH)")
    if missing:
        raise LiftoverUnavailable(
            "GRCh37 liftover is not set up on the bioservice host: missing " + "; ".join(missing)
            + ". docs/DEPLOYMENT.md describes how to provision it.")
    b37 = _under_catalogs("GRCH37_FASTA_PATH", B37_FASTA)
    hg19 = _under_catalogs("HG19_FASTA_PATH", HG19_FASTA)
    return Liftover(bcftools=binary, b37_fasta=str(b37), hg19_fasta=str(hg19),
                    target_fasta=str(target_fasta), chain=str(chain))


def uses_chr_names(path: Path) -> bool:
    """Whether the file writes `chr1` rather than `1`: its first ##contig line, or
    failing that its first record."""
    opener = gzip.open if _is_gzip(path) else open
    with opener(path, "rt", errors="replace") as stream:
        for line in stream:
            if line.startswith("##contig=<ID="):
                return line[len("##contig=<ID="):].lower().startswith("chr")
            if line.startswith("#"):
                continue
            return line.lower().startswith("chr")
    return False


def _is_gzip(path: Path) -> bool:
    with open(path, "rb") as stream:
        return stream.read(2) == b"\x1f\x8b"


def _usable_fasta(path: str) -> bool:
    return bool(path) and os.path.exists(path) and os.path.exists(f"{path}.fai")


def _has_plugin(binary: str) -> bool:
    plugins = Path(binary).resolve().parent.parent / "libexec" / "bcftools" / "liftover.so"
    return plugins.exists() or bool(os.getenv("BCFTOOLS_PLUGINS"))


def bcftools_label(binary: str) -> str:
    try:
        out = subprocess.run([binary, "--version"], capture_output=True, text=True, check=False).stdout
    except OSError:
        return "version unreadable"
    match = re.match(r"bcftools\s+(\S+)", out)
    return match[1] if match else "version unreadable"


def plugin_version(binary: str) -> str:
    """The plugin's own version, from its help text: `(version 2024-09-27 ...)`."""
    try:
        proc = subprocess.run([binary, "+liftover", "-h"], capture_output=True, text=True, check=False)
    except OSError:
        return "unknown"
    match = re.search(r"\(version (\S+)", proc.stdout + proc.stderr)
    return match[1] if match else "unknown"
