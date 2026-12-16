"""Run the phenotype-ranking benchmark: plant each case's variants into the
background trio, rank with Exomiser exactly as EUGLID runs it
(tools/exomiser.py), and record the rank of the causal gene
(docs/VARIANT_PIPELINE.md, "Phenotype ranking with Exomiser").

From bioservice/, on the host that runs Exomiser:
    python benchmarks/phenotype_benchmark.py prepare --background merged.vcf.gz --out background.tagged.vcf.gz
    python benchmarks/phenotype_benchmark.py run --cases cases.jsonl \\
        --background background.tagged.vcf.gz --work work/ --results results.jsonl [--arm default] [--workers 4]
    python benchmarks/phenotype_benchmark.py report --results results.jsonl

`prepare` splits the background once and writes each record's identity into its
ID column, as tools/exomiser.py does for a run. `run` then writes, per case, the
background with the case's records merged in and hands that to Exomiser
(`tagged=True`). A case already in the results file is skipped, so an
interrupted run resumes.

Arms: `default` is Exomiser as EUGLID runs it. `no_whitelist` sets
`exomiser.hg38.use-clinvar-whitelist=false`, so a planted ClinVar variant is not
waved through as known pathogenic: closer to a novel variant, though Exomiser
still reads ClinVar for its own ACMG call.

The rank of a case is the best rank Exomiser gives any of its planted variants:
the rank of the causal gene, under the mode of inheritance that ranked it
highest. A case none of whose variants Exomiser ranks is missed.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from threading import Lock

# Run as a script from bioservice/, the bioservice's own packages are one level up.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from tools import exomiser  # noqa: E402

ARMS = {"default": [], "no_whitelist": ["-Dexomiser.hg38.use-clinvar-whitelist=false"]}
# Planted calls carry depths and qualities a caller would give a clean call, so
# Exomiser's allele-balance and quality filters treat them as they would one.
FORMAT = "GT:AD:DP:GQ"
SAMPLE_VALUES = {"0/0": "0/0:30,0:30:60", "0/1": "0/1:16,15:31:60", "1/1": "1/1:0,31:31:60"}
TOP = (1, 5, 10)


def bcftools(*args, **kwargs):
    return subprocess.run(["bcftools", *args], check=True, capture_output=True, text=True, **kwargs)


def prepare(background: Path, out: Path) -> None:
    work = out.parent
    exomiser._pipeline(exomiser.tag_command(background, out, None if exomiser.declares_end(background)
                                            else _end_header(work)), work)
    bcftools("index", "-t", "-f", str(out))


def _end_header(work: Path) -> Path:
    header = work / "end-header.txt"
    header.write_text(exomiser.END_HEADER)
    return header


def samples(background: Path) -> list[str]:
    return bcftools("query", "-l", str(background)).stdout.split()


def planted_vcf(case: dict, background: Path, order: list[str], roles: dict, path: Path) -> list[str]:
    """The case's records, with the background's header and sample columns, as
    bgzipped and indexed VCF at `path`. Returns their IDs."""
    header = bcftools("view", "-h", str(background)).stdout.splitlines()
    if not any(line.startswith("##FORMAT=<ID=AD,") for line in header):
        header.insert(-1, '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">')
    ids, records = [], []
    for variant in case["variants"]:
        by_role = dict(zip(("proband", "father", "mother"), variant["genotypes"]))
        identity = "|".join([variant["chrom"], str(variant["pos"]), variant["ref"], variant["alt"], "."])
        ids.append(identity)
        calls = [SAMPLE_VALUES[by_role[roles[name]]] for name in order]
        records.append("\t".join([variant["chrom"], str(variant["pos"]), identity, variant["ref"], variant["alt"],
                                  "60", "PASS", ".", FORMAT, *calls]))
    plain = path.with_suffix("")
    plain.write_text("\n".join(header + sorted(records, key=lambda r: int(r.split("\t")[1]))) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    bcftools("index", "-t", "-f", str(path))
    return ids


def case_vcf(background: Path, planted: Path, out: Path) -> None:
    bcftools("concat", "--no-version", "-a", "-Oz", "-o", str(out), str(background), str(planted))


def ranks(variants_tsv: Path, ids: list[str]) -> dict:
    """The best row Exomiser gives any of `ids`: rank, gene, mode of inheritance,
    whether ClinVar whitelisted it, and its ACMG call."""
    best = None
    header = None
    with variants_tsv.open() as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if header is None:
                header = [name.lstrip("#") for name in cols]
                continue
            row = dict(zip(header, cols))
            if row.get("VCF_ID") not in ids or row.get("FILTER") != "PASS" or row.get("MOI") == "ANY":
                continue
            rank = int(row["RANK"])
            if best is None or rank < best["rank"]:
                best = {"rank": rank, "gene": row["GENE_SYMBOL"], "moi": row["MOI"],
                        "score": float(row["EXOMISER_GENE_COMBINED_SCORE"]),
                        "phenotype_score": float(row["EXOMISER_GENE_PHENO_SCORE"]),
                        "whitelisted": row.get("WHITELIST_VARIANT") == "1",
                        "acmg": row.get("EXOMISER_ACMG_CLASSIFICATION"),
                        "acmg_evidence": row.get("EXOMISER_ACMG_EVIDENCE")}
    return best or {"rank": None}


def run_case(case: dict, tool, background: Path, order: list[str], roles: dict, work: Path, arm: str) -> dict:
    case_dir = work / arm / case["case_id"]
    if case_dir.exists():
        shutil.rmtree(case_dir)
    case_dir.mkdir(parents=True)
    started = time.monotonic()
    ids = planted_vcf(case, background, order, roles, case_dir / "planted.vcf.gz")
    vcf = case_dir / "case.vcf.gz"
    case_vcf(background, case_dir / "planted.vcf.gz", vcf)
    by_role = {role: name for name, role in roles.items()}
    pedigree = []
    for name in order:
        role = roles[name]
        person = {"name": name, "family": "CEPH1463", "sex": SEXES[role], "affected": role == "proband"}
        if role == "proband":
            person.update(father=by_role["father"], mother=by_role["mother"])
        pedigree.append(person)
    proband = by_role["proband"]
    try:
        result = exomiser.run(tool, vcf=vcf, work_dir=case_dir, proband=proband, sex=SEXES["proband"],
                              pedigree=pedigree, hpo_terms=case["hpo_terms"], tagged=True,
                              java_options=ARMS[arm])
        found = ranks(Path(result["variants_path"]), ids)
        error = None
    except Exception as exc:  # recorded per case; the run goes on
        found, error = {"rank": None}, f"{type(exc).__name__}: {str(exc)[-400:]}"
    for name in ("case.vcf.gz", "planted.vcf.gz", "planted.vcf.gz.tbi", "exomiser.html"):
        (case_dir / name).unlink(missing_ok=True)
    return {"case_id": case["case_id"], "arm": arm, "kind": case["kind"], "gene": case["gene"],
            "disease": case["disease"], **found, "error": error,
            "seconds": round(time.monotonic() - started, 1), "exomiser": tool.receipt()}


# The background's people: HG001 (NA12878) and her parents.
ROLES = {"NA12878": "proband", "NA12891": "father", "NA12892": "mother"}
SEXES = {"proband": "female", "father": "male", "mother": "female"}


def run(args) -> None:
    tool = exomiser.resolve()
    cases = [json.loads(line) for line in args.cases.read_text().splitlines() if line.strip()]
    done = set()
    if args.results.exists():
        done = {(r["case_id"], r["arm"]) for r in map(json.loads, args.results.read_text().splitlines()) if r.get("error") is None}
    order = samples(args.background)
    roles = {name: ROLES[name] for name in order}
    todo = [case for case in cases if (case["case_id"], args.arm) not in done]
    lock = Lock()
    with ThreadPoolExecutor(args.workers) as pool, args.results.open("a") as out:
        futures = [pool.submit(run_case, case, tool, args.background, order, roles, args.work, args.arm) for case in todo]
        for future in as_completed(futures):
            result = future.result()
            with lock:
                out.write(json.dumps(result) + "\n")
                out.flush()
                print(f"{result['case_id']:<40} rank {result['rank']}  {result['seconds']} s"
                      + (f"  ERROR {result['error'][:120]}" if result["error"] else ""), flush=True)


def summarize(results: list[dict]) -> dict:
    """Per arm, overall and per kind: cases, top-1/5/10, missed, median rank."""
    out = {}
    for arm in sorted({r["arm"] for r in results}):
        rows = [r for r in results if r["arm"] == arm and r.get("error") is None]
        groups = {"all": rows}
        for kind in sorted({r["kind"] for r in rows}):
            groups[kind] = [r for r in rows if r["kind"] == kind]
        for flag in (True, False):
            groups["whitelisted" if flag else "not_whitelisted"] = [r for r in rows if r.get("rank") and r.get("whitelisted") is flag]
        out[arm] = {}
        for name, group in groups.items():
            ranked = sorted(r["rank"] for r in group if r.get("rank"))
            out[arm][name] = {"cases": len(group), **{f"top{k}": sum(1 for r in ranked if r <= k) for k in TOP},
                              "missed": sum(1 for r in group if not r.get("rank")),
                              "median_rank": ranked[len(ranked) // 2] if ranked else None}
        out[arm]["errors"] = sum(1 for r in results if r["arm"] == arm and r.get("error"))
    return out


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--background", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    r = sub.add_parser("run")
    r.add_argument("--cases", type=Path, required=True)
    r.add_argument("--background", type=Path, required=True)
    r.add_argument("--work", type=Path, required=True)
    r.add_argument("--results", type=Path, required=True)
    r.add_argument("--arm", choices=sorted(ARMS), default="default")
    r.add_argument("--workers", type=int, default=4)
    s = sub.add_parser("report")
    s.add_argument("--results", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.command == "prepare":
        prepare(args.background, args.out)
    elif args.command == "run":
        run(args)
    else:
        results = [json.loads(line) for line in args.results.read_text().splitlines() if line.strip()]
        print(json.dumps(summarize(results), indent=1))


if __name__ == "__main__":
    main()
