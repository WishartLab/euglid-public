#!/usr/bin/env python3
"""Build ANNOVAR's hg38_refGeneWithVer gene table from NCBI's current RefSeq.

ANNOVAR's own distributed table stopped at 2022-08-02. This builds the
replacement from UCSC's copy of NCBI's curated RefSeq annotation
(`ncbiRefSeqCurated`: NM_/NR_/YP_, versioned), the same transcripts VEP's RefSeq
cache carries:

    curl -R -O https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqCurated.txt.gz
    python bioservice/scripts/build_gene_table.py \\
        --source ncbiRefSeqCurated.txt.gz \\
        --previous $ANNOVAR_ROOT/humandb/hg38_refGeneWithVer.txt \\
        --fasta $REFERENCE_FASTA_PATH \\
        --retrieve-seq $ANNOVAR_ROOT/retrieve_seq_from_fasta.pl \\
        --out new-humandb/

`curl -R` keeps the server's date on the file, and the script stamps both outputs
with it, because the consequence source reports the table's file date as its
release (variants/catalogs.py) and that release is part of the cache fingerprint.

Two things are not a straight copy:

* **Primary contigs only.** Transcripts on alt, fix and random contigs are dropped:
  the pipeline annotates primary contigs only, and the reference FASTA has no
  others to take their sequence from.
* **Genes NCBI annotates as coding only on a patch.** Where GRCh38's primary
  sequence carries a null or erroneous allele (ABO's O allele, CASP12's stop,
  IFNL4's frameshift, an error in ORAI1), NCBI puts the coding transcript on a fix
  or alt patch and leaves only a non-coding record on the primary contig.
  Dropping patches would make those genes non-coding. For each such gene the
  previous table's primary-contig coding rows are kept: the older RefSeq version,
  aligned to the primary sequence. A gene whose transcripts NCBI retired, or whose
  primary locus NCBI now gives to a paralog (KIR, C4A/C4B, CCL3L1/CCL3L3), is not
  restored; that is NCBI's current reading of the locus.

Writes hg38_refGeneWithVer.txt, hg38_refGeneWithVerMrna.fa (sequences from the
reference FASTA, as ANNOVAR's own were) and hg38_refGeneWithVer.build.json, which
records the source, its date, the counts and every restored row.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import subprocess
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

SOURCE_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqCurated.txt.gz"
TABLE = "hg38_refGeneWithVer.txt"
MRNA = "hg38_refGeneWithVerMrna.fa"
MANIFEST = "hg38_refGeneWithVer.build.json"

# genePred columns with the leading `bin`, as both UCSC and ANNOVAR write them.
NAME, CHROM, STRAND, TX_START, TX_END, CDS_START, CDS_END, GENE = 1, 2, 3, 4, 5, 6, 7, 12


def read_lines(path: Path) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        return [line if line.endswith("\n") else line + "\n"
                for line in handle if line.strip() and not line.startswith("#")]


def fields(line: str) -> list[str]:
    return line.rstrip("\n").split("\t")


def is_primary(chrom: str) -> bool:
    """chr1-22, X, Y, M. Every alt, fix, random and chrUn contig name has an underscore."""
    return "_" not in chrom


def is_coding(row: list[str]) -> bool:
    return row[CDS_START] != row[CDS_END]


def accession(name: str) -> str:
    return name.split(".")[0]


def patch_only_restores(source: list[list[str]], previous: list[list[str]]) -> list[int]:
    """Indexes into `previous` of the rows to keep, as described in the module docstring.

    A gene qualifies when every coding NM_ it had on a primary contig is, in the
    source, placed on patches only, and the source's primary contig has a
    non-coding record over its coding sequence and no coding one.
    """
    primary_coding = {accession(r[NAME]) for r in source
                      if is_primary(r[CHROM]) and r[NAME].startswith("NM_") and is_coding(r)}
    placed = defaultdict(set)
    for r in source:
        placed[accession(r[NAME])].add("primary" if is_primary(r[CHROM]) else "patch")
    on_primary = defaultdict(list)
    for r in source:
        if is_primary(r[CHROM]):
            on_primary[(r[CHROM], r[STRAND])].append(r)

    by_gene = defaultdict(list)
    for index, r in enumerate(previous):
        if is_primary(r[CHROM]) and r[NAME].startswith("NM_") and is_coding(r):
            by_gene[r[GENE]].append(index)

    keep = []
    for indexes in by_gene.values():
        rows = [previous[i] for i in indexes]
        accessions = {accession(r[NAME]) for r in rows}
        if accessions & primary_coding:
            continue
        where = set().union(*(placed.get(a, set()) for a in accessions))
        if where != {"patch"}:
            continue          # retired (absent from the source), or mixed
        coding_over, noncoding_over = False, False
        for r in rows:
            cds_start, cds_end = int(r[CDS_START]), int(r[CDS_END])
            for s in on_primary[(r[CHROM], r[STRAND])]:
                if int(s[TX_START]) < cds_end and int(s[TX_END]) > cds_start:
                    if is_coding(s):
                        coding_over = True
                    else:
                        noncoding_over = True
        if noncoding_over and not coding_over:
            keep.extend(indexes)
    return sorted(keep)


def build(source_path: Path, previous_path: Path, out: Path, source_date: datetime) -> dict:
    source_lines = read_lines(source_path)
    previous_lines = read_lines(previous_path)
    source = [fields(l) for l in source_lines]
    previous = [fields(l) for l in previous_lines]

    kept = [line for line, row in zip(source_lines, source) if is_primary(row[CHROM])]
    restored = patch_only_restores(source, previous)
    out.mkdir(parents=True, exist_ok=True)
    with open(out / TABLE, "w") as handle:
        handle.writelines(kept)
        handle.writelines(previous_lines[i] for i in restored)

    return {
        "source": SOURCE_URL,
        "source_file": str(source_path),
        "source_date": source_date.isoformat(),
        "previous_table": str(previous_path),
        "source_rows": len(source),
        "dropped_off_primary": len(source) - len(kept),
        "rows": len(kept) + len(restored),
        "restored_from_previous": [
            {"gene": previous[i][GENE], "transcript": previous[i][NAME],
             "locus": f"{previous[i][CHROM]}:{previous[i][TX_START]}-{previous[i][TX_END]}"}
            for i in restored
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--source", type=Path, required=True, help="ncbiRefSeqCurated.txt.gz from UCSC")
    parser.add_argument("--previous", type=Path, required=True, help="the table being replaced")
    parser.add_argument("--fasta", type=Path, required=True, help="the GRCh38 primary-assembly FASTA")
    parser.add_argument("--retrieve-seq", type=Path, required=True, help="ANNOVAR's retrieve_seq_from_fasta.pl")
    parser.add_argument("--out", type=Path, required=True, help="directory for the new humandb files")
    parser.add_argument("--source-date", help="ISO time of the source release; defaults to the source file's mtime")
    args = parser.parse_args()

    if args.source_date:
        source_date = datetime.fromisoformat(args.source_date.replace("Z", "+00:00"))
    else:
        source_date = datetime.fromtimestamp(args.source.stat().st_mtime, tz=timezone.utc)

    manifest = build(args.source, args.previous, args.out, source_date)
    subprocess.run(["perl", str(args.retrieve_seq), "--format", "refGene", "--seqfile", str(args.fasta),
                    "--outfile", str(args.out / MRNA), str(args.out / TABLE)], check=True)
    stamp = source_date.timestamp()
    for name in (TABLE, MRNA):
        os.utime(args.out / name, (stamp, stamp))
    manifest["built_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    (args.out / MANIFEST).write_text(json.dumps(manifest, indent=2) + "\n")

    print(f"{manifest['rows']} transcripts ({manifest['dropped_off_primary']} off primary contigs dropped, "
          f"{len(manifest['restored_from_previous'])} rows restored for "
          f"{len({r['gene'] for r in manifest['restored_from_previous']})} genes), dated {source_date.date()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
