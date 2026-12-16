#!/usr/bin/env python
"""One-time provisioning of the GRCh38 reference FASTA for `bcftools norm`.

Builds a chr-named GRCh38 reference containing ONLY the 25 assembled
chromosomes (chr1..chr22, chrX, chrY, chrM) — no alt / random / unplaced
contigs — using the project's NCBI Datasets tooling (``tools.NCBIDatasets``).
``--chromosomes`` restricts the download to assembled molecules, so the
scaffolds never come down. Each contig header is then rewritten from its RefSeq
accession (``NC_000001.11``, ...) to the ``chr*`` name that
``services.VCFileParser`` uses when normalizing uploads, so ``bcftools norm -f``
finds matching contigs. Finally it builds the ``.fai`` index.

Once this exists, ``VCFileProcessor._apply_bcftools_norm`` switches from
"split multi-allelics only" to full left-alignment / parsimony of indels.

Run ONCE per bioservice server, inside the euglid conda env::

    conda run -n euglid python scripts/fetch_reference.py
    # (or: conda activate euglid-bio && python scripts/fetch_reference.py)

Idempotent: if the FASTA + ``.fai`` already exist it does nothing. Override the
destination with ``REFERENCE_FASTA_PATH`` and the source assembly with
``REFERENCE_ACCESSION`` (default ``GCF_000001405.40``, GRCh38.p14 RefSeq — the
same assembly whose ``NC_`` accessions are stored in the Rails DB). Needs ~7 GB
free disk transiently, ~3.1 GB after the work dir is cleaned up.
"""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

# Make the bioservice root importable when run as a standalone script, and
# import config FIRST: it mirrors NCBI_* into os.environ, which NCBIDatasets
# reads at import time.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pysam  # noqa: E402  (guaranteed in the euglid-bio conda env)

from config import settings  # noqa: E402
from services.VCFileParser import VCFileProcessor  # noqa: E402
from tools import NCBIDatasets  # noqa: E402

# GRCh38.p14 RefSeq assembly: its primary chromosomes carry the exact NC_
# accessions in VCFileProcessor.GRCH38_CHR_TO_ACCESSION (and in the Rails DB).
ACCESSION = os.getenv("REFERENCE_ACCESSION", "GCF_000001405.40")


def _write_renamed_fasta(src_fna_paths, acc_to_chr, dest: Path) -> int:
    """Stream the downloaded FASTA(s), keep only contigs in ``acc_to_chr`` and
    rewrite each header (RefSeq accession -> chr* name). O(1) memory; sequence
    lines are copied verbatim so faidx's equal-line-length invariant holds.
    Returns the number of distinct chromosomes written."""
    tmp = dest.with_name(dest.name + ".part")
    written: set[str] = set()
    with open(tmp, "w") as out:
        for fna in src_fna_paths:
            keep = False
            with open(fna, "r") as fh:
                for line in fh:
                    if line.startswith(">"):
                        acc = line[1:].split()[0]
                        chrom = acc_to_chr.get(acc)
                        keep = chrom is not None
                        if keep:
                            out.write(f">{chrom}\n")
                            written.add(chrom)
                    elif keep:
                        out.write(line)
    tmp.replace(dest)
    return len(written)


def main() -> int:
    fasta = Path(settings.reference_fasta_path)
    fai = fasta.with_name(fasta.name + ".fai")
    fasta.parent.mkdir(parents=True, exist_ok=True)

    if fasta.exists() and fai.exists():
        print(f"[fetch_reference] already provisioned: {fasta} (+ .fai). Nothing to do.")
        return 0
    if fasta.exists() and not fai.exists():
        print(f"[fetch_reference] FASTA present but unindexed; running faidx on {fasta}")
        pysam.faidx(str(fasta))
        print("[fetch_reference] done.")
        return 0

    # accession -> chr* name (e.g. NC_000001.11 -> chr1). The authoritative map
    # the VCF normalizer uses, so the reference names match normalized uploads.
    acc_to_chr = {acc: chrom for chrom, acc in VCFileProcessor.GRCH38_CHR_TO_ACCESSION.items()}

    work_dir = fasta.parent / "_ncbi_work"
    try:
        print(f"[fetch_reference] fetching assembled chromosomes for {ACCESSION} via NCBI Datasets")
        fna_files = NCBIDatasets.downloadReferenceFasta(ACCESSION, str(work_dir))
        print(f"[fetch_reference] writing chr-named reference -> {fasta}")
        n = _write_renamed_fasta(fna_files, acc_to_chr, fasta)
        if n == 0:
            raise RuntimeError(
                "No contigs matched GRCH38_CHR_TO_ACCESSION — the downloaded "
                "FASTA headers did not carry the expected NC_ accessions "
                f"(accession {ACCESSION})."
            )
        expected = len(acc_to_chr)
        if n < expected:
            print(
                f"[fetch_reference] WARNING: wrote {n}/{expected} chromosomes "
                "(some assembled molecules were missing from the download)."
            )
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

    print(f"[fetch_reference] indexing (faidx) {fasta}")
    pysam.faidx(str(fasta))

    print(f"[fetch_reference] done. {n} chromosomes ready at {fasta}")
    print("[fetch_reference] bcftools norm -f will now left-align / normalize indels.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
