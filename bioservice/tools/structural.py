"""Structural variants with AnnotSV and repeat expansions with stranger
(docs/VARIANT_PIPELINE.md, "Structural variants and repeat expansions").

Since 2026-11-13 a run takes a person's copy-number, SV and repeat-expansion
files beside the main VCF, and their records load. EUGLID's structural source
and ClinGen CNV scorer read deletions and duplications; nothing read where an
insertion, inversion or breakend falls, or how long a repeat is. Two published
tools now do:

- AnnotSV (Geoffroy et al., Bioinformatics 2018; 3.5.9) annotates each SV with
  the genes it touches and where (``Location``: ``txStart-txEnd`` is a whole gene
  inside it, ``intron9-intron9`` a breakpoint or insertion in intron 9), each
  gene's OMIM morbid status, GenCC grades and ClinGen HI/TS, and the known
  pathogenic and benign SVs it overlaps. It ranks deletions and duplications
  only (its ``SVrankingINS`` and ``SVrankingINV`` return no score, and breakends
  reach no ranking), under its implementation of the ACMG/ClinGen CNV scoring:
  ``ACMG_class`` 1 to 5, ``AnnotSV_ranking_score``, ``AnnotSV_ranking_criteria``.
  Those are the records EUGLID's own scorer reads, so that class is a second
  opinion, never the suggestion. AnnotSV also reads a breakend pair as one event
  and types it by orientation (a deletion, duplication, inversion or
  translocation); a breakend pair is not a copy-number observation, and ranked
  as one, 17 breakend records (nine events read as deletions or duplications of
  33 to 404 genes) came out class 5 in NA12878, a healthy genome (2026-11-17).
  For a breakend that ranking and the
  known-pathogenic match are withheld, and for any SV that is not a deletion or
  duplication the genes kept are those its breakpoints fall in: an inversion
  leaves the genes inside it whole.
- stranger (Clinical Genomics Stockholm, 0.10.2) reads ExpansionHunter's (and
  DRAGEN's) repeat calls against its catalogue of disease loci and says whether
  each is normal, a pre-mutation or a full mutation, with the locus's normal
  maximum and pathogenic minimum, the disease and its inheritance.

Records are split and given their identity as their ID (tools/record_ids.py),
so Rails matches each answer to its allele. stranger reads the proband's column
only, since it reports the most severe genotype in a record. Nothing here
classifies anything.
"""
from __future__ import annotations

import csv
import json
import os
import re
import subprocess
import time
from pathlib import Path

from tools.record_ids import END_HEADER, ID_FORMAT, TaggingFailed, _pipeline, declares_end

# Symbolic and breakend alleles other than repeat counts, and sequence changes of
# 50 bases or more (AnnotSV's own minimum).
SV_EXPRESSION = ('(ALT~"^<" && ALT!~"^<STR") || ALT~"\\[" || ALT~"\\]" '
                 '|| strlen(REF)>=50 || strlen(ALT)>=50')
STR_EXPRESSION = 'ALT~"^<STR"'
CANDIDATE_ANNOTSV = ["/apps/euglid/miniforge3/envs/annotsv/bin/AnnotSV",
                     "/apps/euglid/miniconda3/envs/annotsv/bin/AnnotSV"]
CANDIDATE_STRANGER = ["/apps/euglid/miniforge3/envs/stranger/bin/stranger",
                      "/apps/euglid/miniconda3/envs/stranger/bin/stranger"]
DEFAULT_ANNOTATIONS = "/mnt/data/euglid/knowledge/annotsv"
# AnnotSV's ACMG_class, in EUGLID's tier words. Anything else ("NA" for an
# insertion, "full=5" on a split row) is no class.
CLASS = {"5": "pathogenic", "4": "likely_pathogenic", "3": "uncertain_significance",
         "2": "likely_benign", "1": "benign"}
ANNOTSV_COLUMNS = {"ID", "Annotation_mode", "SV_type", "Gene_name", "ACMG_class", "AnnotSV_ranking_score",
                   "AnnotSV_ranking_criteria"}
# The known-SV columns of the query's own kind: a common inversion spanning an
# insertion says nothing about the insertion. Pathogenic insertions, losses and
# gains are catalogued; inversions only as benign; breakends as neither.
KIND = {"DEL": "loss", "DUP": "gain", "INS": "ins", "INV": "inv"}
PATHOGENIC_KINDS = {"loss", "gain", "ins"}
# Copy-number changes, whose every gene is affected; for any other SV only the
# genes at its breakpoints are.
COPY_NUMBER = {"DEL", "DUP"}
WHOLE_GENE = "txStart-txEnd"
# Genes described in full per SV (disease genes first), and symbols listed.
GENE_LIMIT = 10
SYMBOL_LIMIT = 200
STRONG_GENCC = {"definitive", "strong"}
TEXT_LIMIT = 160
STR_FIELDS = {"STR_STATUS": "status", "STR_NORMAL_MAX": "normal_max", "STR_PATHOLOGIC_MIN": "pathologic_min",
              "Disease": "disease", "InheritanceMode": "inheritance", "REPID": "locus", "DisplayRU": "repeat_unit",
              "Source": "source", "SourceId": "source_id"}


class StructuralFailed(RuntimeError):
    """A tool ran and did not finish."""


def _binary(variable: str, candidates: list[str]) -> str | None:
    override = os.getenv(variable)
    if override:
        return override if os.path.isfile(override) else None
    return next((path for path in candidates if os.path.isfile(path)), None)


def annotsv_annotations() -> Path | None:
    """The directory holding AnnotSV's Annotations_Human/, or None."""
    root = Path(os.getenv("ANNOTSV_ANNOTATIONS", DEFAULT_ANNOTATIONS))
    for candidate in (root, root / "AnnotSV"):
        if (candidate / "Annotations_Human").is_dir():
            return candidate
    return None


def select(source: Path, out: Path, expression: str, work_dir: Path, sample: str | None = None) -> int:
    """The records matching `expression`, split and tagged, at `out`. Returns
    how many there are."""
    header = None
    commands = []
    if not declares_end(source):
        header = work_dir / f"{out.stem}.end-header.txt"
        header.write_text(END_HEADER)
        commands.append(["bcftools", "annotate", "--no-version", "-h", str(header), "-Ou", str(source)])
    first = ["bcftools", "view", "--no-version", "-i", expression]
    if sample:
        first += ["-s", sample]
    commands.append(first + ["-Ou", "-" if header else str(source)])
    commands.append(["bcftools", "norm", "--no-version", "-m", "-any", "-Ou", "-"])
    commands.append(["bcftools", "view", "--no-version", "-i", expression, "-Ou", "-"])
    commands.append(["bcftools", "annotate", "--no-version", "--set-id", ID_FORMAT, "-Oz", "-o", str(out), "-"])
    try:
        _pipeline(commands, work_dir)
    except TaggingFailed as exc:
        raise StructuralFailed(str(exc)) from exc
    if header:
        header.unlink(missing_ok=True)
    count = subprocess.run(["bcftools", "view", "-H", str(out)], capture_output=True, text=True, check=True).stdout
    return sum(1 for line in count.splitlines() if line)


def stranger(records: Path, work_dir: Path, binary: str) -> dict[str, dict]:
    """{ID => stranger's reading} for the proband's repeat calls."""
    resources = next(Path(binary).parent.parent.glob("lib/python*/site-packages/stranger/resources"), None)
    chr_names = subprocess.run(["bcftools", "view", "-H", str(records)], capture_output=True, text=True,
                               check=True).stdout.startswith("chr")
    catalog = resources / ("variant_catalog_hg38.json" if chr_names else "variant_catalog_grch38.json") if resources else None
    command = [binary, *(["-f", str(catalog)] if catalog else []), str(records)]
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    if done.returncode != 0:
        raise StructuralFailed(f"stranger failed: {done.stderr.strip()[-400:]}")
    found = {}
    for line in done.stdout.splitlines():
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        info = dict(item.split("=", 1) for item in cols[7].split(";") if "=" in item)
        if "STR_STATUS" not in info:
            continue
        reading = {key: info[source] for source, key in STR_FIELDS.items() if source in info}
        for key in ("normal_max", "pathologic_min"):
            if reading.get(key, "").isdigit():
                reading[key] = int(reading[key])
        format_keys = cols[8].split(":") if len(cols) > 9 else []
        call = dict(zip(format_keys, cols[9].split(":"))) if len(cols) > 9 else {}
        if call.get("REPCN"):
            reading["repeat_units"] = call["REPCN"]
        found[cols[2]] = reading
    return found


def annotsv_version(binary: str) -> str:
    """The version AnnotSV's launcher states in its header ("# AnnotSV 3.5.9")."""
    try:
        with open(binary, errors="replace") as handle:
            head = handle.read(2000)
    except OSError:
        return ""
    found = re.search(r"AnnotSV (\d+\.\d+(?:\.\d+)?)", head)
    return found.group(1) if found else ""


def annotsv(records: Path, work_dir: Path, binary: str, annotations: Path) -> dict[str, dict]:
    """{ID => AnnotSV's reading} for the structural records."""
    out = work_dir / "annotsv.tsv"
    out.unlink(missing_ok=True)
    env = {**os.environ, "PATH": f"{Path(binary).parent}:{os.environ.get('PATH', '')}"}
    # Both modes: the full row carries the ranking and the SV's known-SV overlaps,
    # one split row per gene carries where in that gene it falls and the gene's
    # disease links. -SVinputInfo 1 keeps the input's ID column, our join key.
    command = [binary, "-SVinputFile", str(records), "-outputFile", str(out), "-outputDir", str(work_dir),
               "-annotationsDir", str(annotations), "-genomeBuild", "GRCh38", "-annotationMode", "both",
               "-SVinputInfo", "1"]
    done = subprocess.run(command, capture_output=True, text=True, check=False, env=env, cwd=work_dir)
    if done.returncode != 0 or not out.is_file():
        raise StructuralFailed(f"AnnotSV failed: {(done.stdout + done.stderr).strip()[-500:]}")
    return read_annotsv(out)


def _value(row: dict, column: str) -> str | None:
    value = (row.get(column) or "").strip()
    return None if value in ("", "NA", ".") else value


def _number(row: dict, column: str) -> float | None:
    try:
        return float(_value(row, column))
    except (TypeError, ValueError):
        return None


def _items(row: dict, column: str, limit: int) -> list[str]:
    return [item.strip() for item in (_value(row, column) or "").split(";") if item.strip()][:limit]


def _text(value: str | None) -> str | None:
    if not value:
        return None
    return value if len(value) <= TEXT_LIMIT else value[:TEXT_LIMIT - 1] + "…"


def _gene(row: dict) -> dict:
    """One split row: where the SV falls in this gene and what the gene causes."""
    gene = {
        "gene": row["Gene_name"].strip(),
        "location": _value(row, "Location"),
        "cds_percent": _number(row, "Overlapped_CDS_percent"),
        "morbid": _value(row, "OMIM_morbid") == "yes" or None,
        "omim_phenotype": _text(_value(row, "OMIM_phenotype")),
        "gencc": _items(row, "GenCC_classification", 3) or None,
        "gencc_disease": _text(_value(row, "GenCC_disease")),
        "hi": _value(row, "HI"),
        "ts": _value(row, "TS"),
    }
    return {key: value for key, value in gene.items() if value is not None}


def _disease_first(genes: list[dict]) -> list[dict]:
    def weight(gene: dict) -> int:
        grades = {grade.lower() for grade in gene.get("gencc", [])}
        if grades & STRONG_GENCC:
            return 0
        return 1 if gene.get("morbid") or grades else 2
    return sorted(genes, key=weight)[:GENE_LIMIT]


def _full(row: dict) -> dict:
    """The full row: the SV's ranking, its genes, and the known SVs of its kind."""
    sv_type = _value(row, "SV_type")
    acmg_class = _value(row, "ACMG_class")
    acmg_class = acmg_class if acmg_class in CLASS else None
    gene_count = _number(row, "Gene_count")
    reading = {
        "sv_type": sv_type,
        "class": CLASS.get(acmg_class),
        "acmg_class": acmg_class,
        "score": _number(row, "AnnotSV_ranking_score"),
        "criteria": _items(row, "AnnotSV_ranking_criteria", 20),
        "gene_count": int(gene_count) if gene_count is not None else None,
        "gene_symbols": _items(row, "Gene_name", SYMBOL_LIMIT),
    }
    kind = KIND.get(sv_type or "")
    if kind in PATHOGENIC_KINDS:
        phenotypes = _items(row, f"P_{kind}_phen", 3)
        sources = _items(row, f"P_{kind}_source", 5)
        if phenotypes or sources:
            reading["pathogenic"] = {"kind": kind, "phenotypes": [_text(p) for p in phenotypes], "sources": sources}
    if kind:
        sources = _items(row, f"B_{kind}_source", 5)
        if sources:
            reading["benign"] = {"kind": kind, "sources": sources, "af_max": _number(row, f"B_{kind}_AFmax")}
    return reading


def _breakend(key: str) -> bool:
    """Whether the record behind an ID (tools/record_ids.py) is a breakend."""
    fields = key.split("|")
    return len(fields) >= 5 and ("[" in fields[3] or "]" in fields[3])


def _settle(key: str, reading: dict, genes: list[dict]) -> dict:
    """What of AnnotSV's reading stands for this record: no ranking for a
    breakend, and only the genes at the breakpoints for anything that is not a
    copy-number change."""
    breakend = _breakend(key)
    if breakend:
        reading["breakend"] = True
        for field in ("class", "acmg_class", "score", "criteria", "pathogenic"):
            reading.pop(field, None)
    if breakend or reading.get("sv_type") not in COPY_NUMBER:
        at_breakpoints = [gene for gene in genes if gene.get("location") != WHOLE_GENE]
        reading["gene_symbols"] = [gene["gene"] for gene in at_breakpoints][:SYMBOL_LIMIT]
        reading["gene_count"] = len(at_breakpoints)
        reading["genes_whole"] = len(genes) - len(at_breakpoints)
        genes = at_breakpoints
    reading["genes"] = _disease_first(genes)
    return {name: value for name, value in reading.items() if value not in (None, [], {})}


def read_annotsv(path: Path) -> dict[str, dict]:
    """AnnotSV's table (both modes), one reading per input ID."""
    found: dict[str, dict] = {}
    genes: dict[str, list[dict]] = {}
    with path.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        missing = ANNOTSV_COLUMNS - set(rows.fieldnames or [])
        if missing:
            raise StructuralFailed(f"AnnotSV's table lacks {', '.join(sorted(missing))}")
        for row in rows:
            key = (row.get("ID") or "").strip()
            if not key:
                continue
            mode = row.get("Annotation_mode")
            if mode == "full":
                found[key] = _full(row)
            elif mode == "split" and _value(row, "Gene_name"):
                genes.setdefault(key, []).append(_gene(row))
    return {key: _settle(key, reading, genes.get(key, [])) for key, reading in found.items()}


def run(source: Path, work_dir: Path, proband: str) -> dict:
    """Both tools over one run's file; results as JSONL at work_dir/structural.jsonl."""
    started = time.monotonic()
    work_dir.mkdir(parents=True, exist_ok=True)
    out = work_dir / "structural.jsonl"
    receipt = {"annotsv": None, "stranger": None}
    results: dict[str, dict] = {}

    sv_records = work_dir / "sv.vcf.gz"
    sv_count = select(source, sv_records, SV_EXPRESSION, work_dir)
    annotsv_bin, annotations = _binary("ANNOTSV_BIN", CANDIDATE_ANNOTSV), annotsv_annotations()
    if not sv_count:
        receipt["annotsv"] = {"skipped": "the run has no structural records"}
    elif not annotsv_bin or not annotations:
        receipt["annotsv"] = {"skipped": "AnnotSV or its annotations are not installed on this host "
                                         "(the `annotsv` conda env and ANNOTSV_ANNOTATIONS)"}
    else:
        tool_started = time.monotonic()
        readings = annotsv(sv_records, work_dir, annotsv_bin, annotations)
        for key, reading in readings.items():
            results.setdefault(key, {})["annotsv"] = reading
        types: dict[str, int] = {}
        for reading in readings.values():
            types[reading.get("sv_type", "?")] = types.get(reading.get("sv_type", "?"), 0) + 1
        receipt["annotsv"] = {"tool": f"AnnotSV {annotsv_version(annotsv_bin)}".strip(), "annotations": str(annotations),
                              "records": sv_count, "read": len(readings), "sv_types": types,
                              "ranked": sum(1 for r in readings.values() if r.get("class")),
                              "breakends": sum(1 for r in readings.values() if r.get("breakend")),
                              "with_genes": sum(1 for r in readings.values() if r.get("gene_symbols")),
                              "seconds": round(time.monotonic() - tool_started, 1)}

    str_records = work_dir / "str.vcf.gz"
    str_count = select(source, str_records, STR_EXPRESSION, work_dir, sample=proband)
    stranger_bin = _binary("STRANGER_BIN", CANDIDATE_STRANGER)
    if not str_count:
        receipt["stranger"] = {"skipped": "the run has no repeat-expansion records"}
    elif not stranger_bin:
        receipt["stranger"] = {"skipped": "stranger is not installed on this host (the `stranger` conda env)"}
    else:
        readings = stranger(str_records, work_dir, stranger_bin)
        for key, reading in readings.items():
            results.setdefault(key, {})["str"] = reading
        statuses = {}
        for reading in readings.values():
            statuses[reading.get("status")] = statuses.get(reading.get("status"), 0) + 1
        receipt["stranger"] = {"tool": "stranger 0.10.2", "records": str_count, "known_loci": len(readings),
                               "statuses": statuses}

    with out.open("w") as handle:
        for key, reading in results.items():
            handle.write(json.dumps({"id": key, **reading}) + "\n")
    for path in (sv_records, str_records):
        path.unlink(missing_ok=True)
    return {"results_path": str(out), "receipt": {**receipt, "seconds": round(time.monotonic() - started, 1)}}
