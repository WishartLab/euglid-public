"""Build the planted-variant cases for the phenotype-ranking benchmark
(docs/VARIANT_PIPELINE.md, "Phenotype ranking with Exomiser").

A case is a known disease variant from ClinVar, planted into a real trio with
the genotypes its mode of inheritance gives an affected child of unaffected
parents, and HPO terms drawn from that disease's own annotations in HPO's
phenotype.hpoa, then made imprecise and noisy the way published benchmarks do
(Robinson et al., Genome Res 2014; Smedley et al., Nat Protoc 2015): some terms
are replaced by a parent term, and one term from another disease is added.

From bioservice/:
    python benchmarks/phenotype_cases.py --clinvar clinvar.vcf.gz \\
        --hpoa phenotype.hpoa --obo hp.obo --genes-to-disease genes_to_disease.txt \\
        --background merged.vcf.gz --out cases.jsonl [--cases 100] [--seed 20261117]

What is chosen, and why:
- ClinVar pathogenic or likely pathogenic, at two stars or more (multiple
  submitters without conflict, expert panel or practice guideline), one gene.
- A coding or splice-site change of at most 50 bases: Exomiser's exome preset,
  which EUGLID runs, sets intronic, UTR and intergenic variants aside by design.
- A disease (OMIM) that HPO annotates with at least MIN_TERMS phenotypes and
  exactly one mode of inheritance, and that HPO links to the variant's gene.
- Not at a position where the background proband already has a call.

The proband of the background is a daughter (HG001), so a disease inherited
X-linked recessively cannot be planted in an affected child of unaffected
parents; those are left out and the report says so.
"""
from __future__ import annotations

import argparse
import json
import random
import re
import subprocess
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path

PATHOGENIC = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
REVIEWED = {"criteria_provided,_multiple_submitters,_no_conflicts", "reviewed_by_expert_panel", "practice_guideline"}
CODING = {"missense_variant", "nonsense", "stop_gained", "frameshift_variant", "splice_donor_variant",
          "splice_acceptor_variant", "inframe_deletion", "inframe_insertion", "inframe_indel", "stop_lost",
          "initiator_codon_variant", "start_lost"}
CONTIGS = {str(n) for n in range(1, 23)} | {"X"}
MAX_LENGTH = 50
MIN_TERMS = 5
TERMS_PER_CASE = 5
IMPRECISION = 0.5
# HPO's modes of inheritance (aspect I).
MOI = {"HP:0000006": "AD", "HP:0000007": "AR", "HP:0001423": "XLD", "HP:0001419": "XLR"}
# Terms too general to stand in for a clinician's.
TOO_GENERAL = {"HP:0000001", "HP:0000118", "HP:0000005", "HP:0012823", "HP:0032443"}
EXCLUDED_FREQUENCY = "HP:0040285"
# The share of each kind of case, before availability.
MIX = {"de_novo": 0.45, "homozygous": 0.25, "compound_het": 0.20, "x_dominant_de_novo": 0.10}
# Genotypes as [proband, father, mother], per kind (a compound het has one per variant).
GENOTYPES = {
    "de_novo": [["0/1", "0/0", "0/0"]],
    "x_dominant_de_novo": [["0/1", "0/0", "0/0"]],
    "homozygous": [["1/1", "0/1", "0/1"]],
    "compound_het": [["0/1", "0/1", "0/0"], ["0/1", "0/0", "0/1"]],
}


@dataclass
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str
    clinvar_id: str
    gene: str
    disease: str
    stars: str


@dataclass
class Case:
    case_id: str
    kind: str
    gene: str
    disease: str
    disease_name: str
    moi: str
    variants: list[dict]
    hpo_terms: list[str]
    terms_from_disease: list[str] = field(default_factory=list)
    noise_term: str | None = None


def read_obo(path: Path) -> dict[str, list[str]]:
    """term id => its is_a parents, for terms that are not obsolete."""
    parents, current, obsolete = {}, None, False
    for line in path.read_text().splitlines():
        if line == "[Term]":
            if current and not obsolete:
                parents.setdefault(current, [])
            current, obsolete = None, False
        elif line.startswith("id: HP:"):
            current = line[4:].strip()
            parents.setdefault(current, [])
        elif line.startswith("is_a: ") and current:
            parents[current].append(line[6:].split(" ! ")[0].strip())
        elif line.startswith("is_obsolete: true") and current:
            obsolete = True
            parents.pop(current, None)
    return parents


def read_hpoa(path: Path) -> tuple[dict, dict, dict]:
    """(disease => phenotype terms, disease => modes of inheritance, disease => name)."""
    terms, moi, names = defaultdict(list), defaultdict(set), {}
    for line in path.read_text().splitlines():
        if line.startswith("#") or line.startswith("database_id"):
            continue
        cols = line.split("\t")
        if len(cols) < 11 or cols[2] == "NOT":
            continue
        disease, name, term, frequency, aspect = cols[0], cols[1], cols[3], cols[7], cols[10]
        names[disease] = name
        if aspect == "P" and frequency != EXCLUDED_FREQUENCY and not frequency.startswith("0/"):
            if term not in terms[disease]:
                terms[disease].append(term)
        elif aspect == "I" and term in MOI:
            moi[disease].add(MOI[term])
    return terms, moi, names


def read_gene_disease(path: Path) -> set[tuple[str, str]]:
    """(gene symbol, disease id) pairs HPO links."""
    pairs = set()
    for line in path.read_text().splitlines()[1:]:
        cols = line.split("\t")
        if len(cols) >= 4:
            pairs.add((cols[1], cols[3]))
    return pairs


def clinvar_records(path: Path):
    """ClinVar's VCF as rows, through bcftools query."""
    fields = "%CHROM\\t%POS\\t%REF\\t%ALT\\t%ID\\t%INFO/CLNSIG\\t%INFO/CLNREVSTAT\\t%INFO/CLNDISDB\\t%INFO/GENEINFO\\t%INFO/MC\\n"
    with subprocess.Popen(["bcftools", "query", "-f", fields, str(path)], stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            yield line.rstrip("\n").split("\t")


def eligible(rows, terms, moi, gene_disease):
    """The ClinVar variants a case can be made of."""
    for chrom, pos, ref, alt, clinvar_id, clnsig, revstat, disdb, geneinfo, mc in rows:
        if chrom not in CONTIGS or clnsig not in PATHOGENIC or revstat not in REVIEWED:
            continue
        if alt in (".", "") or not re.fullmatch(r"[ACGT]+", ref + alt) or max(len(ref), len(alt)) > MAX_LENGTH:
            continue
        if "|" in geneinfo or geneinfo == ".":
            continue
        consequences = {item.split("|")[-1] for item in mc.split(",")} if mc != "." else set()
        if not consequences & CODING:
            continue
        gene = geneinfo.split(":")[0]
        for disease in re.findall(r"OMIM:(\d+)", disdb):
            disease = f"OMIM:{disease}"
            if len(terms.get(disease, [])) >= MIN_TERMS and len(moi.get(disease, ())) == 1 \
                    and (gene, disease) in gene_disease:
                yield Variant(f"chr{chrom}", int(pos), ref, alt, clinvar_id, gene, disease, revstat)
                break


def kind_for(variant: Variant, moi: dict) -> str | None:
    mode = next(iter(moi[variant.disease]))
    if variant.chrom == "chrX":
        return "x_dominant_de_novo" if mode == "XLD" else None
    return {"AD": "de_novo", "AR": "homozygous"}.get(mode)


def imprecise_terms(disease_terms: list[str], parents: dict, rng: random.Random) -> tuple[list[str], list[str]]:
    """TERMS_PER_CASE of a disease's terms, each replaced by a parent term with
    probability IMPRECISION (never by one too general to be a clinician's)."""
    chosen = rng.sample(disease_terms, min(TERMS_PER_CASE, len(disease_terms)))
    out = []
    for term in chosen:
        options = [parent for parent in parents.get(term, []) if parent not in TOO_GENERAL]
        out.append(rng.choice(options) if options and rng.random() < IMPRECISION else term)
    return chosen, list(dict.fromkeys(out))


def build(variants: list[Variant], terms: dict, moi: dict, names: dict, parents: dict,
          count: int, rng: random.Random) -> list[Case]:
    """Draw `count` cases in MIX's proportions, one per gene, from what is eligible."""
    by_kind = defaultdict(list)
    by_gene_disease = defaultdict(list)
    for variant in variants:
        kind = kind_for(variant, moi)
        if kind:
            by_kind[kind].append(variant)
        if kind == "homozygous":
            by_gene_disease[(variant.gene, variant.disease)].append(variant)
    pairs = [sorted(group, key=lambda v: (v.chrom, v.pos))[:2]
             for group in by_gene_disease.values() if len(group) >= 2]
    rng.shuffle(pairs)
    for kind in by_kind:
        rng.shuffle(by_kind[kind])

    diseases = sorted(terms)
    used_genes, cases = set(), []
    for kind, share in MIX.items():
        wanted = round(count * share)
        pool = pairs if kind == "compound_het" else [[variant] for variant in by_kind.get(kind, [])]
        for group in pool:
            if wanted == 0:
                break
            gene, disease = group[0].gene, group[0].disease
            if gene in used_genes:
                continue
            used_genes.add(gene)
            chosen, hpo = imprecise_terms(terms[disease], parents, rng)
            noise_disease = rng.choice([other for other in diseases if other != disease])
            noise = rng.choice(terms[noise_disease])
            if noise not in hpo:
                hpo.append(noise)
            variants_out = [{**{k: v for k, v in asdict(variant).items() if k in ("chrom", "pos", "ref", "alt", "clinvar_id")},
                             "genotypes": genotypes}
                            for variant, genotypes in zip(group, GENOTYPES[kind])]
            cases.append(Case(case_id=f"{kind}-{len(cases) + 1:03d}-{gene}", kind=kind, gene=gene, disease=disease,
                              disease_name=names.get(disease, ""), moi=next(iter(moi[disease])),
                              variants=variants_out, hpo_terms=hpo, terms_from_disease=chosen, noise_term=noise))
            wanted -= 1
    return cases


def called_positions(background: Path, variants: list[Variant]) -> set[tuple[str, int]]:
    """Positions where the background already has a record."""
    regions = "\n".join(f"{v.chrom}\t{v.pos}" for v in variants)
    out = subprocess.run(["bcftools", "query", "-R", "/dev/stdin", "-f", "%CHROM\\t%POS\\n", str(background)],
                         input=regions, capture_output=True, text=True, check=True).stdout
    return {(chrom, int(pos)) for chrom, pos in (line.split("\t") for line in out.splitlines())}


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--clinvar", type=Path, required=True)
    parser.add_argument("--hpoa", type=Path, required=True)
    parser.add_argument("--obo", type=Path, required=True)
    parser.add_argument("--genes-to-disease", type=Path, required=True)
    parser.add_argument("--background", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cases", type=int, default=100)
    parser.add_argument("--seed", type=int, default=20261117)
    args = parser.parse_args(argv)

    terms, moi, names = read_hpoa(args.hpoa)
    parents = read_obo(args.obo)
    terms = {disease: [t for t in found if t in parents] for disease, found in terms.items()}
    variants = list(eligible(clinvar_records(args.clinvar), terms, moi, read_gene_disease(args.genes_to_disease)))
    taken = called_positions(args.background, variants)
    variants = [v for v in variants if (v.chrom, v.pos) not in taken]
    cases = build(variants, terms, moi, names, parents, args.cases, random.Random(args.seed))
    with args.out.open("w") as handle:
        for case in cases:
            handle.write(json.dumps(asdict(case)) + "\n")
    counts = defaultdict(int)
    for case in cases:
        counts[case.kind] += 1
    print(json.dumps({"eligible_variants": len(variants), "cases": len(cases), "by_kind": counts,
                      "seed": args.seed, "clinvar": str(args.clinvar), "hpoa": str(args.hpoa)}, indent=1))


if __name__ == "__main__":
    main()
