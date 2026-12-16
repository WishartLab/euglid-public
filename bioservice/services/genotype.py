"""
Genotype / zygosity parsing for the v1 raw-row VCF pipeline.

The v1 pipeline reads variants as raw tab-split VCF rows (not via the
``vcfparser`` object model used by the legacy ``parse_records`` path), so this
module parses genotype straight from the FORMAT + sample columns.

Design notes:
- **Graceful for site-only VCFs.** ClinVar / dbVar / gnomAD reference files and
  many submissions have no FORMAT/sample columns; those yield empty fields
  rather than raising.
- **First sample only.** Multi-sample VCFs are parsed for the first sample;
  per-sample storage is a future ``genotypes`` child table.
- The raw GT string is preserved verbatim (including phase, e.g. ``0|1``);
  zygosity is the interpreted label.
"""

from typing import Optional, Dict, Any


def _to_int(value: Optional[str]) -> Optional[int]:
    if value is None or value in ("", "."):
        return None
    try:
        return int(value)
    except (ValueError, TypeError):
        return None


def _to_float(value: Optional[str]) -> Optional[float]:
    if value is None or value in ("", "."):
        return None
    try:
        return float(value)
    except (ValueError, TypeError):
        return None


def parse_zygosity(gt: Optional[str]) -> str:
    """
    Interpret a VCF GT allele field as a zygosity label. Returns one of
    ``heterozygous``, ``homozygous_alt``, ``homozygous_ref``, ``hemizygous``,
    ``missing``, or ``""`` when there is no GT at all.
    """
    if not gt:
        return ""
    # Normalize phased ("|") to unphased ("/") for interpretation.
    alleles = gt.replace("|", "/").split("/")
    called = [a for a in alleles if a != "."]
    if not called:
        return "missing"
    if len(alleles) == 1:
        # Haploid call (e.g. male chrX/chrY, mitochondria).
        return "homozygous_ref" if called[0] == "0" else "hemizygous"
    if len(called) < len(alleles):
        # Half-called (./1, ./0) is not haploid: DRAGEN writes ./1 for a
        # copy-number gain. One allele carried makes a carrier; none says nothing.
        return "heterozygous" if any(a != "0" for a in called) else "missing"
    distinct = set(called)
    if distinct == {"0"}:
        return "homozygous_ref"
    if len(distinct) == 1:
        return "homozygous_alt"          # e.g. 1/1, 2/2
    return "heterozygous"                  # e.g. 0/1, 1/2 (compound het)


def parse_genotype(format_field: Optional[str], sample_field: Optional[str]) -> Dict[str, Any]:
    """
    Parse a FORMAT spec + first-sample value into genotype / quality fields.

    Returns a dict with keys: ``genotype_raw``, ``zygosity``, ``read_depth``
    (DP), ``allele_depth`` (AD, raw string), ``variant_allele_frequency`` (VAF),
    and ``genotype_quality`` (GQ). Missing values are ``None`` / ``""``.
    """
    out: Dict[str, Any] = {
        "genotype_raw": "",
        "zygosity": "",
        "read_depth": None,
        "allele_depth": "",
        "variant_allele_frequency": None,
        "genotype_quality": None,
    }

    if not format_field or not sample_field or format_field == "." or sample_field == ".":
        return out

    fields = dict(zip(format_field.split(":"), sample_field.split(":")))

    gt = fields.get("GT", "")
    out["genotype_raw"] = gt
    out["zygosity"] = parse_zygosity(gt)
    out["read_depth"] = _to_int(fields.get("DP"))
    out["genotype_quality"] = _to_int(fields.get("GQ"))

    ad = fields.get("AD", "")
    out["allele_depth"] = ad if ad and ad != "." else ""

    # VAF: prefer an explicit VAF/AF FORMAT field; otherwise derive from AD
    # (allele depths: ref,alt1,alt2,... → VAF = sum(alt) / sum(all)).
    vaf = _to_float(fields.get("VAF")) or _to_float(fields.get("AF"))
    if vaf is None and out["allele_depth"]:
        try:
            counts = [int(x) for x in ad.split(",") if x not in ("", ".")]
            total = sum(counts)
            if len(counts) >= 2 and total > 0:
                vaf = sum(counts[1:]) / total
        except ValueError:
            vaf = None
    out["variant_allele_frequency"] = round(vaf, 4) if vaf is not None else None

    return out
