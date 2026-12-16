#!/usr/bin/env python
"""Build inferred pea TF -> target links from the pea transcriptomic atlas.

Inputs (all pinned and checksum-verified by `rake regulatory:build_pea_atlas`):

- the transcriptomic atlas (Kodjovi et al., Zenodo 15635249): DESeq2-normalised
  expression of 44,756 pea genome v1a genes across 81 conditions from 7 studies;
- the pea TF catalogue (Zenodo 7968044): 1,807 v1a genes with a PlantTFDB family;
- the v1a proteome (URGI) and the RefSeq proteins of the browsed assembly,
  exported by Rails with the NCBI GeneID as the FASTA id.

Both datasets use Cameor v1a gene IDs (Psat1g000040). EUKLID browses the
RefSeq ZW6 assembly (GCF_024323335.1), whose genes have NCBI GeneIDs, so the
first step maps v1a genes to RefSeq genes:

1. DIAMOND both ways; the best hit of a gene is the best hit over its isoforms.
2. Keep reciprocal best hits with >= 95% identity and >= 80% coverage of both
   proteins, where no other gene scores within 95% of the best bitscore.
3. Keep only pairs on corresponding chromosomes. v1a encodes the chromosome in
   the gene ID (Psat3g... is on chr3); the RefSeq chromosome comes from the
   FASTA header, and the correspondence is the majority over all pairs.

Then, on the mapped genes only, co-expression is scored as ATTED-II style
mutual rank (sqrt of each gene's rank in the other's Pearson list) on log2
expression. It is computed twice: on the atlas as given, and with each study
centred, so differences between studies (one sampled only seeds, another only
anthers) cannot create a link on their own. A TF -> gene link is kept when its
mutual rank is <= 10 in both. Co-expression has no direction or sign: a pair of
two catalogue TFs yields a link each way, and every link is an inferred
candidate, not evidence of binding, activation or repression.

Outputs in --out-dir: pea.tsv (the links Rails ingests), gene_map.tsv (the
v1a -> RefSeq mapping with the reason a gene was not mapped) and manifest.json.
The script never connects to PostgreSQL.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np

MAX_MUTUAL_RANK = 10
MIN_IDENTITY = 95.0
MIN_COVERAGE = 0.8
AMBIGUITY_RATIO = 0.95
MIN_MAX_EXPRESSION = 10.0   # normalised count in at least one condition
MIN_LOG_SD = 0.1

_SHEET_NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
_REL_ID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
_V1A_GENE = re.compile(r"^(Psat(\d)g\d+|Psat0s\d+g\d+)$")
EDGE_COLUMNS = ["tf_gene_id", "target_gene_id", "tf_v1a", "target_v1a", "tf_family",
                "mutual_rank", "mutual_rank_centred", "pearson_r", "pearson_r_centred"]


# --- xlsx (stdlib only; the conda env has no openpyxl) -----------------------

def _column(ref: str) -> int:
    n = 0
    for ch in re.match(r"[A-Z]+", ref).group(0):
        n = n * 26 + ord(ch) - 64
    return n - 1


def xlsx_rows(path: Path, sheet: int):
    """Yield each non-empty row of the sheet at index `sheet` as a list of strings."""
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.parse(z.open("xl/sharedStrings.xml")).getroot()
            for si in root.findall(f"{{{_SHEET_NS}}}si"):
                shared.append("".join(t.text or "" for t in si.iter(f"{{{_SHEET_NS}}}t")))
        sheets = ET.parse(z.open("xl/workbook.xml")).getroot().find(f"{{{_SHEET_NS}}}sheets")
        rels = {r.get("Id"): r.get("Target") for r in ET.parse(z.open("xl/_rels/workbook.xml.rels")).getroot()}
        target = rels[list(sheets)[sheet].get(_REL_ID)].lstrip("/")
        target = target if target.startswith("xl/") else f"xl/{target}"
        for _, el in ET.iterparse(z.open(target)):
            if el.tag != f"{{{_SHEET_NS}}}row":
                continue
            cells = {}
            for c in el.findall(f"{{{_SHEET_NS}}}c"):
                v = c.find(f"{{{_SHEET_NS}}}v")
                if c.get("t") == "s" and v is not None:
                    value = shared[int(v.text)]
                elif c.get("t") == "inlineStr":
                    value = "".join(t.text or "" for t in c.iter(f"{{{_SHEET_NS}}}t"))
                else:
                    value = v.text if v is not None else ""
                cells[_column(c.get("r"))] = value.strip()
            if cells:
                yield [cells.get(i, "") for i in range(max(cells) + 1)]
            el.clear()


def read_atlas(path: Path) -> tuple[list[str], list[str], np.ndarray]:
    """(conditions, v1a genes, expression matrix) from the Atlas_data sheet."""
    conditions, genes, values = None, [], []
    for row in xlsx_rows(path, 1):
        if conditions is None:
            if len(row) > 2 and row[0] == "" and all(row[1:]):
                conditions = row[1:]
            continue
        if _V1A_GENE.match(row[0]):
            genes.append(row[0])
            values.append([float(x) if x else 0.0 for x in row[1:len(conditions) + 1]])
    if not conditions or not genes:
        raise ValueError(f"{path}: no condition header or no v1a gene rows in the atlas sheet")
    return conditions, genes, np.asarray(values, dtype=np.float64)


def read_tf_catalogue(path: Path) -> dict[str, str]:
    """v1a gene -> PlantTFDB family from Table 1."""
    families = {row[0]: row[1] for row in xlsx_rows(path, 0) if len(row) > 1 and _V1A_GENE.match(row[0])}
    if not families:
        raise ValueError(f"{path}: no v1a TF rows in Table 1")
    return families


# --- v1a -> RefSeq gene mapping ---------------------------------------------

def v1a_gene(protein_id: str) -> str:
    return re.sub(r"\.\d+$", "", protein_id)


def v1a_chromosome(gene: str) -> str | None:
    m = _V1A_GENE.match(gene)
    return f"chr{m.group(2)}" if m and m.group(2) else None


def refseq_chromosomes(fasta: Path) -> dict[str, str]:
    """GeneID -> chromosome accession from '>GeneID chromosome:start-stop' headers."""
    chromosomes = {}
    for line in open(fasta):
        if line.startswith(">"):
            gene_id, location = line[1:].split()[:2]
            chromosomes[gene_id] = location.split(":")[0]
    return chromosomes


def best_hits(path: Path, query_gene, subject_gene) -> dict[str, dict]:
    """Per query gene: best subject gene, its scores, and the best score of any other gene."""
    best: dict[str, dict] = {}
    for line in open(path):
        q, s, pident, length, qlen, slen, _evalue, bits = line.rstrip("\n").split("\t")
        q, s, bits = query_gene(q), subject_gene(s), float(bits)
        cur = best.get(q)
        hit = {"gene": s, "bits": bits, "pident": float(pident),
               "qcov": int(length) / int(qlen), "scov": int(length) / int(slen), "runner_up": 0.0}
        if cur is None:
            best[q] = hit
        elif bits > cur["bits"]:
            hit["runner_up"] = cur["bits"] if cur["gene"] != s else cur["runner_up"]
            best[q] = hit
        elif s != cur["gene"]:
            cur["runner_up"] = max(cur["runner_up"], bits)
    return best


def map_genes(forward: dict, reverse: dict, refseq_chr: dict[str, str]) -> dict[str, dict]:
    """v1a gene -> {"gene_id", "status", ...}; status is "mapped" or why it is not."""
    rbh = {a: h for a, h in forward.items() if reverse.get(h["gene"], {}).get("gene") == a}
    votes = Counter((v1a_chromosome(a), refseq_chr.get(h["gene"])) for a, h in rbh.items() if v1a_chromosome(a))
    correspondence = {}
    for (v1a_chr, refseq), _n in votes.most_common():
        correspondence.setdefault(v1a_chr, refseq)

    mapping = {}
    for a, h in forward.items():
        entry = {"gene_id": h["gene"], "pident": h["pident"], "qcov": h["qcov"], "scov": h["scov"]}
        back = reverse.get(h["gene"], {})
        ambiguous = max(h["runner_up"] / h["bits"], back.get("runner_up", 0.0) / back["bits"] if back else 0.0)
        if a not in rbh:
            entry["status"] = "not_reciprocal"
        elif h["pident"] < MIN_IDENTITY or min(h["qcov"], h["scov"]) < MIN_COVERAGE:
            entry["status"] = "weak_match"
        elif ambiguous >= AMBIGUITY_RATIO:
            entry["status"] = "ambiguous"
        elif v1a_chromosome(a) is None or correspondence.get(v1a_chromosome(a)) != refseq_chr.get(h["gene"]):
            entry["status"] = "other_chromosome"
        else:
            entry["status"] = "mapped"
        mapping[a] = entry
    return mapping


# --- co-expression ------------------------------------------------------------

def _unit_rows(m: np.ndarray) -> np.ndarray:
    # A gene flat in every study has no variation once studies are centred; it
    # correlates 0 with everything instead of producing NaN ranks.
    m = m - m.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(m, axis=1, keepdims=True)
    return (m / np.where(norms > 0, norms, 1.0)).astype(np.float32)


def mutual_ranks(x: np.ndarray, sources: np.ndarray, block: int = 2000) -> tuple[np.ndarray, np.ndarray]:
    """Pearson r and mutual rank of each source row against every row (self = inf)."""
    z = _unit_rows(x)
    n = z.shape[0]
    r = z[sources] @ z.T
    r[np.arange(len(sources)), sources] = -2.0
    rank_in_source = np.empty(r.shape, dtype=np.float64)
    rank_in_source[np.arange(len(sources))[:, None], np.argsort(-r, axis=1, kind="stable")] = np.arange(1, n + 1)
    rank_in_target = np.empty(r.shape, dtype=np.float64)
    for start in range(0, n, block):
        b = z[start:start + block] @ z.T
        b[np.arange(b.shape[0]), np.arange(start, start + b.shape[0])] = -2.0
        ordered = np.sort(b, axis=1)
        for row in range(b.shape[0]):
            rank_in_target[:, start + row] = 1 + n - np.searchsorted(ordered[row], b[row, sources], side="right")
    mr = np.sqrt(rank_in_source * rank_in_target)
    mr[np.arange(len(sources)), sources] = np.inf
    return r, mr


def study_of(condition: str) -> str:
    return condition.split("_")[0]


def coexpression_links(conditions, genes, matrix, families, mapping):
    keep = [i for i, g in enumerate(genes) if mapping.get(g, {}).get("status") == "mapped"]
    x = np.log2(matrix[keep] + 1.0)
    expressed = (x.max(axis=1) >= math.log2(MIN_MAX_EXPRESSION + 1)) & (x.std(axis=1) > MIN_LOG_SD)
    x = x[expressed]
    names = [genes[i] for i, e in zip(keep, expressed) if e]
    sources = np.array([i for i, g in enumerate(names) if g in families], dtype=np.int64)
    if len(sources) == 0:
        raise ValueError("no catalogue TF is both mapped and expressed")

    r_raw, mr_raw = mutual_ranks(x, sources)
    centred = x.copy()
    studies = np.array([study_of(c) for c in conditions])
    for study in np.unique(studies):
        cols = studies == study
        centred[:, cols] -= centred[:, cols].mean(axis=1, keepdims=True)
    r_cen, mr_cen = mutual_ranks(centred, sources)

    links = []
    for k, t in zip(*np.nonzero((mr_raw <= MAX_MUTUAL_RANK) & (mr_cen <= MAX_MUTUAL_RANK))):
        tf, target = names[sources[k]], names[t]
        links.append({
            "tf_gene_id": mapping[tf]["gene_id"], "target_gene_id": mapping[target]["gene_id"],
            "tf_v1a": tf, "target_v1a": target, "tf_family": families[tf],
            "mutual_rank": round(float(mr_raw[k, t]), 2), "mutual_rank_centred": round(float(mr_cen[k, t]), 2),
            "pearson_r": round(float(r_raw[k, t]), 3), "pearson_r_centred": round(float(r_cen[k, t]), 3),
        })
    links.sort(key=lambda l: (max(l["mutual_rank"], l["mutual_rank_centred"]), l["tf_v1a"], l["target_v1a"]))
    stats = {"genes_scored": len(names), "tfs_scored": int(len(sources)), "studies": int(len(np.unique(studies))),
             "conditions": len(conditions), "links": len(links),
             "tfs_with_links": len({l["tf_v1a"] for l in links})}
    return links, stats


# --- driver -------------------------------------------------------------------

def run_diamond(diamond: str, query: Path, subject: Path, out: Path, workdir: Path, threads: int) -> None:
    db = workdir / f"{subject.stem}.dmnd"
    subprocess.run([diamond, "makedb", "--in", str(subject), "-d", str(db), "--quiet"], check=True)
    subprocess.run([diamond, "blastp", "-d", str(db), "-q", str(query), "-o", str(out),
                    "--threads", str(threads), "-b", "1", "-c", "1", "--max-target-seqs", "5",
                    "--evalue", "1e-10", "--quiet", "--outfmt", "6",
                    "qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"], check=True)


def md5(path: Path) -> str:
    digest = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_atomically(path: Path, text: str) -> None:
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, suffix=".tmp") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, path)


def build(args) -> dict:
    out = Path(args.out_dir)
    work = out / "build"
    work.mkdir(parents=True, exist_ok=True)
    conditions, genes, matrix = read_atlas(Path(args.atlas))
    families = read_tf_catalogue(Path(args.tf_catalogue))
    refseq_chr = refseq_chromosomes(Path(args.refseq_proteins))
    if not refseq_chr:
        raise ValueError(f"{args.refseq_proteins}: no RefSeq proteins")

    forward_tsv, reverse_tsv = work / "v1a_vs_refseq.tsv", work / "refseq_vs_v1a.tsv"
    run_diamond(args.diamond, Path(args.v1a_proteins), Path(args.refseq_proteins), forward_tsv, work, args.threads)
    run_diamond(args.diamond, Path(args.refseq_proteins), Path(args.v1a_proteins), reverse_tsv, work, args.threads)
    mapping = map_genes(best_hits(forward_tsv, v1a_gene, str), best_hits(reverse_tsv, str, v1a_gene), refseq_chr)

    links, stats = coexpression_links(conditions, genes, matrix, families, mapping)
    if not links:
        raise ValueError("co-expression produced no links; refusing to write an empty source")

    lines = ["v1a_gene\tstatus\tgene_id\tpident\tqcov\tscov"]
    for g in genes:
        m = mapping.get(g, {"status": "no_hit"})
        lines.append("\t".join([g, m["status"], m.get("gene_id", ""), str(m.get("pident", "")),
                                f"{m['qcov']:.2f}" if "qcov" in m else "", f"{m['scov']:.2f}" if "scov" in m else ""]))
    write_atomically(out / "build" / "gene_map.tsv", "\n".join(lines) + "\n")
    rows = ["\t".join(EDGE_COLUMNS)] + ["\t".join(str(l[c]) for c in EDGE_COLUMNS) for l in links]
    write_atomically(out / "pea.tsv", "\n".join(rows) + "\n")

    statuses = Counter(mapping.get(g, {"status": "no_hit"})["status"] for g in genes)
    tf_statuses = Counter(mapping.get(g, {"status": "no_hit"})["status"] for g in families)
    diamond_version = subprocess.run([args.diamond, "version"], capture_output=True, text=True).stdout.strip()
    manifest = {
        "thresholds": {"max_mutual_rank": MAX_MUTUAL_RANK, "min_identity": MIN_IDENTITY,
                       "min_coverage": MIN_COVERAGE, "ambiguity_ratio": AMBIGUITY_RATIO,
                       "min_max_expression": MIN_MAX_EXPRESSION, "min_log_sd": MIN_LOG_SD},
        "inputs": {name: {"path": str(p), "md5": md5(Path(p))} for name, p in
                   [("atlas", args.atlas), ("tf_catalogue", args.tf_catalogue),
                    ("v1a_proteins", args.v1a_proteins), ("refseq_proteins", args.refseq_proteins)]},
        "diamond": diamond_version,
        "atlas_genes": dict(statuses), "catalogue_tfs": dict(tf_statuses),
        "coexpression": stats,
    }
    write_atomically(out / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    return manifest


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--atlas", required=True)
    p.add_argument("--tf-catalogue", required=True)
    p.add_argument("--v1a-proteins", required=True)
    p.add_argument("--refseq-proteins", required=True)
    p.add_argument("--diamond", default="diamond")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--out-dir", required=True)
    manifest = build(p.parse_args(argv))
    print(json.dumps({"atlas_genes": manifest["atlas_genes"], "catalogue_tfs": manifest["catalogue_tfs"],
                      "coexpression": manifest["coexpression"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
