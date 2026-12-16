"""X3: ANNOVAR's consequences against VEP's, on the same transcript.

The human pipeline types consequences with ANNOVAR (refGene), which the
published cascade filters on, and takes HGVS and MANE from VEP. Where both speak
about the same transcript they should agree; this measures how often they do on
a real genome, GIAB HG002, restricted to the variants within 15 bp of a refGene
exon, where consequence is not simply "intronic" or "intergenic".

ANNOVAR reports one effect per variant, the most severe over every transcript,
so it is read per transcript from its own AAChange detail
(`GENE:NM_x:exonN:c.G2647A:p.N883H`) for the transcript VEP picked as MANE
Select. VEP's call is the most severe coding term on that transcript.

From bioservice/, with the catalogs the service uses:
  python benchmarks/consequence_concordance.py --vcf HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
      --catalog-root $VARIANT_CATALOG_ROOT --annovar-root $ANNOVAR_ROOT --fasta $REFERENCE_FASTA_PATH --out out/
No database. Writes summary.json and rows.tsv.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants import binaries  # noqa: E402
from variants.catalogs import Catalogs  # noqa: E402

CODING = ("missense", "synonymous", "stop_gained", "stop_lost", "start_lost", "frameshift", "inframe_indel")

VEP_CLASS = {
    "missense_variant": "missense", "synonymous_variant": "synonymous", "stop_gained": "stop_gained",
    "stop_lost": "stop_lost", "start_lost": "start_lost", "frameshift_variant": "frameshift",
    "inframe_deletion": "inframe_indel", "inframe_insertion": "inframe_indel",
    "protein_altering_variant": "inframe_indel", "stop_retained_variant": "synonymous",
    "start_retained_variant": "synonymous",
    "splice_donor_variant": "splice_site", "splice_acceptor_variant": "splice_site",
}
ONE_TO_THREE = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
    "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "X": "Ter", "*": "Ter",
}


def vep_class(consequence: str | None) -> str:
    terms = [t for t in str(consequence or "").split(",") if t]
    for term in terms:
        if VEP_CLASS.get(term) in CODING:
            return VEP_CLASS[term]
    if any(VEP_CLASS.get(t) == "splice_site" for t in terms):
        return "splice_site"
    return "non_coding"


def annovar_class(protein: str | None, payload: dict) -> str:
    """One refGene transcript's class from ANNOVAR's own p. notation."""
    if protein:
        m = re.fullmatch(r"p\.([A-Z*])(\d+)([A-Z*])", protein)
        if m:
            ref, pos, alt = m.groups()
            if ref == alt:
                return "synonymous"
            if alt in "X*":
                return "stop_gained"
            if ref in "X*":
                return "stop_lost"
            if pos == "1" and ref == "M":
                return "start_lost"
            return "missense"
        if "fs" in protein:
            return "frameshift"
        if re.search(r"del|ins|dup", protein):
            return "inframe_indel"
        if re.fullmatch(r"p\.M1\?", protein):
            return "start_lost"
    regions = str(payload.get("typeseq") or "").split(";")
    distance = payload.get("distance_splice_junction")
    if "splicing" in regions and "exonic" not in regions and distance is not None and distance <= 2:
        return "splice_site"
    return "non_coding"


def annovar_on(transcript: str, payload: dict):
    """(c., p.) on `transcript` from ANNOVAR's per-transcript detail, version-insensitive."""
    want = transcript.split(".")[0]
    for entry in payload.get("transcript_consequences") or []:
        parts = str(entry).split(":")
        if len(parts) >= 4 and parts[1].split(".")[0] == want:
            cdna = next((p for p in parts if p.startswith("c.")), None)
            protein = next((p for p in parts if p.startswith("p.")), None)
            return cdna, protein
    return None, None


def standard_cdna(annovar_cdna: str | None) -> str | None:
    """ANNOVAR's c.G2647A as HGVS c.2647G>A (substitutions only)."""
    m = re.fullmatch(r"c\.([ACGT])(-?\d+)([ACGT])", annovar_cdna or "")
    return f"c.{m[2]}{m[1]}>{m[3]}" if m else None


def three_letter(annovar_protein: str | None) -> str | None:
    m = re.fullmatch(r"p\.([A-Z*])(\d+)([A-Z*])", annovar_protein or "")
    if not m:
        return None
    ref, pos, alt = m.groups()
    if ref == alt:
        return f"p.{ONE_TO_THREE[ref]}{pos}="
    return f"p.{ONE_TO_THREE[ref]}{pos}{ONE_TO_THREE[alt]}"


def exon_regions(refgene: Path, out: Path, flank: int = 15) -> int:
    rows = set()
    with refgene.open() as handle:
        for line in handle:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 11 or "_" in cols[2]:
                continue
            for start, end in zip(cols[9].rstrip(",").split(","), cols[10].rstrip(",").split(",")):
                rows.add((cols[2], max(1, int(start) + 1 - flank), int(end) + flank))
    order = {f"chr{n}": i for i, n in enumerate([*range(1, 23), "X", "Y"])}
    with out.open("w") as fh:
        for chrom, start, end in sorted(rows, key=lambda r: (order.get(r[0], 99), r[1])):
            fh.write(f"{chrom}\t{start}\t{end}\n")
    return len(rows)


def read_loci(vcf: Path, regions: Path) -> list[dict]:
    proc = subprocess.run([binaries.resolve("bcftools"), "query", "-R", str(regions), "-f",
                           "%CHROM\t%POS\t%REF\t%ALT\n", str(vcf)], capture_output=True, text=True, check=True)
    loci, seen = [], set()
    for line in proc.stdout.splitlines():
        chrom, pos, ref, alts = line.split("\t")
        for alt in alts.split(","):
            if alt == "*" or (chrom, pos, ref, alt) in seen:
                continue
            seen.add((chrom, pos, ref, alt))
            loci.append({"key": len(loci), "chrom": chrom, "pos": int(pos), "ref": ref, "alt": alt})
    return loci


def compare(loci, consequence, vep) -> tuple[list[dict], dict]:
    rows = []
    for locus in loci:
        annovar = consequence.get(locus["key"], {})
        ensembl = vep.get(locus["key"], {})
        mane = ensembl.get("vep_mane_select")
        row = {"locus": f"{locus['chrom']}:{locus['pos']}:{locus['ref']}:{locus['alt']}", "mane": mane,
               "vep": vep_class(ensembl.get("vep_consequence")), "vep_hgvsc": ensembl.get("vep_hgvsc"),
               "vep_hgvsp": ensembl.get("vep_hgvsp")}
        if mane:
            cdna, protein = annovar_on(mane, annovar)
            row.update(annovar=annovar_class(protein, annovar), annovar_cdna=cdna, annovar_protein=protein)
        rows.append(row)

    on_mane = [r for r in rows if r["mane"]]
    agree = [r for r in on_mane if r["annovar"] == r["vep"]]
    matrix = Counter((r["annovar"], r["vep"]) for r in on_mane)
    snv = [r for r in on_mane if standard_cdna(r.get("annovar_cdna")) and r.get("vep_hgvsc")]
    snv_c = sum(1 for r in snv if r["vep_hgvsc"].split(":", 1)[-1] == standard_cdna(r["annovar_cdna"]))
    proteins = [r for r in on_mane if three_letter(r.get("annovar_protein")) and r.get("vep_hgvsp")]
    protein_agree = sum(1 for r in proteins if r["vep_hgvsp"].split(":", 1)[-1].replace("%3D", "=") == three_letter(r["annovar_protein"]))
    coding_vep = [r for r in on_mane if r["vep"] in CODING]
    summary = {
        "alleles": len(rows), "on_mane_select": len(on_mane),
        "class_agreement": round(len(agree) / len(on_mane), 4) if on_mane else None,
        "coding_by_vep": len(coding_vep),
        "coding_agreement": round(sum(1 for r in coding_vep if r["annovar"] == r["vep"]) / len(coding_vep), 4) if coding_vep else None,
        "by_vep_class": {c: {"n": sum(1 for r in on_mane if r["vep"] == c),
                             "agree": sum(1 for r in on_mane if r["vep"] == c and r["annovar"] == c)}
                         for c in (*CODING, "splice_site", "non_coding")},
        "disagreements": {f"{a} vs {v}": n for (a, v), n in matrix.most_common() if a != v},
        "hgvs_c_substitutions": {"n": len(snv), "agree": snv_c},
        "hgvs_p_substitutions": {"n": len(proteins), "agree": protein_agree},
    }
    return rows, summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--catalog-root", required=True)
    parser.add_argument("--annovar-root", required=True)
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--batch", type=int, default=5_000)
    args = parser.parse_args(argv)

    from variants.sources.consequence import ConsequenceSource
    from variants.sources.vep import VepSource

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    catalogs = Catalogs(Path(args.catalog_root), Path(args.annovar_root), Path(args.fasta))
    consequence_source, vep_source = ConsequenceSource(catalogs), VepSource(catalogs)
    for source in (consequence_source, vep_source):
        usable, detail = source.available()
        if not usable:
            raise SystemExit(f"{source.name} unavailable: {detail}")

    with tempfile.TemporaryDirectory() as tmp:
        regions = Path(tmp) / "exons.regions"
        exon_count = exon_regions(Path(args.annovar_root) / "humandb" / "hg38_refGeneWithVer.txt", regions)
        loci = read_loci(Path(args.vcf), regions)

    consequence, vep = {}, {}
    for start in range(0, len(loci), args.batch):
        batch = loci[start:start + args.batch]
        consequence.update(consequence_source.annotate(batch))
        vep.update(vep_source.annotate(batch))
        print(f"{min(start + args.batch, len(loci))}/{len(loci)} annotated", flush=True)

    rows, summary = compare(loci, consequence, vep)
    summary = {"vcf": Path(args.vcf).name, "exon_regions": exon_count, "measured_at": datetime.now(timezone.utc).isoformat(),
               "releases": {"consequence": catalogs.release("consequence"), "vep": catalogs.release("vep")}, **summary}
    (out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (out / "rows.tsv").open("w") as fh:
        keys = ["locus", "mane", "annovar", "vep", "annovar_cdna", "vep_hgvsc", "annovar_protein", "vep_hgvsp"]
        fh.write("\t".join(keys) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(k) or "") for k in keys) + "\n")
    print(json.dumps({k: summary[k] for k in ("alleles", "on_mane_select", "class_agreement", "coding_agreement")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
