"""Non-human, artifact-backed small-variant annotation, its result tables and exports."""
from __future__ import annotations

import hashlib
import logging
import math
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pysam

from clients import rails_client
from config import settings
from schemas import PipelineResult
from services.upload_integrity import NO_RECORDS, TRUNCATION_ERRORS, incomplete_message
from services.vcf_normalization import norm_args, version_label
from variants.eukaryote_io import (file_lock, java, read_json, run_tool, safe_path,
                                   sha256, text_input, tool_versions, write_json)
from variants.eukaryote_reference import verify_bundle
from variants.eukaryote_map import reference_genes, write_map
from variants.eukaryote_tables import PAGE_SIZE, build_tables

log = logging.getLogger(__name__)
# 3: results are Parquet tables queried with DuckDB rather than JSON pages; the
# annotation itself is unchanged from 2.
PIPELINE_VERSION = "eukaryote-vcf-3"
IMPACT_ORDER = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}
RESEARCH_USE_NOTICE = "For research use only. SnpEff impact describes a predicted consequence, not a clinical classification."
ANN_FIELDS = ("allele", "consequence", "impact", "gene", "gene_id", "feature_type", "transcript",
              "biotype", "rank", "hgvs_c", "hgvs_p", "cdna_position", "cds_position",
              "protein_position", "distance", "warnings")
BASES = re.compile(r"[ACGTN]+", re.I)
# IUPAC ambiguity codes other than N. VCF allows only A, C, G, T and N in REF and
# ALT, but some references carry these codes (TAIR10 has 469), and a catalogue
# dumped from such a reference copies them: Ensembl Plants writes `W  WA` at
# Arabidopsis 1:17111309. bcftools norm cannot check them against the reference
# and SnpEff cannot read them, so the record is set aside and counted rather than
# failing a file whose other records are fine.
AMBIGUOUS = re.compile(r"[ACGTNRYSWKMBDHV]*[RYSWKMBDHV][ACGTNRYSWKMBDHV]*", re.I)
SKIPPED_EXAMPLES = 10
# How a catalogue is named on the job status page; its key stays the bundle name.
CATALOG_LABELS = {"eva": "EVA"}


def _human_build(name, length):
    """The human build a contig's exact length belongs to, or None. Only a refusal's
    wording uses it: a name proves nothing (mouse and many plants call theirs chr1
    or 1), so the length must equal a human chromosome's. The tables are the ones the
    human path refuses GRCh37 and T2T-CHM13 with, loaded only when a file is refused."""
    if length is None:
        return None
    from services.VCFileParser import VCFileProcessor as human
    label = name[3:] if name.lower().startswith("chr") else name
    label = "chr" + {"MT": "M", "mt": "M", "m": "M", "x": "X", "y": "Y"}.get(label, label)
    for build, table in (("GRCh38", human.GRCH38_CHROM_LENGTHS), ("GRCh37", human.GRCH37_CHROM_LENGTHS),
                         ("T2T-CHM13", human.CHM13_CHROM_LENGTHS)):
        if table.get(label) == length:
            return build
    return None


def _unknown_contig(name, length, where, assembly):
    """Why a contig the reference does not have stops the file, in words a submitter
    can act on: a human file is sent to the Human VCF tab, anything else is told
    which name and which reference disagree."""
    build = _human_build(name, length)
    if build:
        return (f"This VCF is human: contig {name} is {length} bases, the {build} length ({where}). "
                "Submit it on the Human VCF tab; this form annotates other eukaryotes against their own references.")
    return (f"The VCF names contig {name} ({where}), which is not a sequence of the selected reference {assembly}. "
            f"Check that the variants were called against {assembly} and that the file uses that reference's sequence names.")


def canonicalize_vcf(source, target, aliases, lengths, assembly, annotation_prefixes=(), max_records=None,
                     require_records=False):
    """Preserve FORMAT and raw headers, replacing only verified contig identifiers.

    `max_records` refuses a file as soon as it passes that many data lines, so a
    catalogue too large to tabulate fails in seconds rather than hours in.
    `require_records` refuses a header-only file: a submission with nothing to
    annotate, where a catalogue's emptiness is the bundle build's to judge.
    """
    header = False
    records = 0
    submitted = 0
    ambiguous = 0
    ambiguous_examples = []
    ad = False
    assembly_evidence = []
    samples = []
    def stale_annotation(name):
        return name in {"ANN", "LOF", "NMD", "EUK_OLD"} or name.startswith(annotation_prefixes)

    with text_input(source) as src, open(target, "w") as out:
        for number, line in enumerate(src, 1):
            if line.startswith("##"):
                if header:
                    raise ValueError(f"Unexpected header at VCF line {number}")
                if line.startswith(("##assembly=", "##reference=", "##contig=")):
                    for declared in re.findall(r"GC[AF]_\d{9}\.\d+", line):
                        if declared != assembly:
                            raise ValueError(f"VCF declares {declared}, but the selected reference is {assembly}")
                        assembly_evidence.append(declared)
                    if re.search(r"\b(?:GRCh3[78]|hg19|hg38)\b", line, re.I):
                        raise ValueError("This VCF declares a human assembly; use Human VCF")
                if line.startswith("##contig="):
                    match = re.search(r"\bID=([^,>]+)", line)
                    canonical = aliases.get(match[1]) if match else None
                    if not canonical:
                        declared = re.search(r"\blength=(\d+)", line, re.I)
                        raise ValueError(_unknown_contig(match[1] if match else "without an ID",
                                                         int(declared[1]) if declared else None,
                                                         f"header line {number}", assembly))
                    length = re.search(r"\blength=(\d+)", line, re.I)
                    if length and int(length[1]) != lengths[canonical]:
                        raise ValueError(f"VCF contig length disagrees with the reference: {canonical}")
                    continue
                ad |= line.startswith("##FORMAT=<ID=AD,")
                # Existing consequences are stale after normalization/reannotation.
                info_header = re.match(r"##INFO=<ID=([^,>]+)", line)
                if info_header and stale_annotation(info_header[1]):
                    continue
                out.write(line)
                continue
            if line.startswith("#CHROM\t"):
                if header:
                    raise ValueError("Duplicate VCF column header")
                columns = line.rstrip("\r\n").split("\t")
                if columns[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
                    raise ValueError("Invalid VCF column header")
                if len(columns) == 9 or (len(columns) > 8 and columns[8] != "FORMAT"):
                    raise ValueError("VCF FORMAT column requires sample columns")
                samples = columns[9:]
                if len(samples) != len(set(samples)) or any(not s for s in samples):
                    raise ValueError("VCF sample names must be nonempty and unique")
                for contig, length in lengths.items():
                    out.write(f"##contig=<ID={contig},length={length}>\n")
                out.write(f"##EUGLIDResearchUse={RESEARCH_USE_NOTICE}\n")
                out.write(line)
                header = True
                continue
            if not header or line.startswith("#") or not line.strip():
                raise ValueError(f"Malformed VCF at line {number}; a valid #CHROM header is required")
            columns = line.rstrip("\r\n").split("\t")
            if len(columns) != (9 + len(samples) if samples else 8):
                raise ValueError(f"Wrong number of columns at VCF line {number}")
            contig = aliases.get(columns[0])
            if not contig:
                raise ValueError(_unknown_contig(columns[0], None, f"line {number}", assembly))
            submitted += 1
            if max_records and submitted > max_records:
                raise ValueError(f"This VCF has more than {max_records:,} records, the limit for other-eukaryote VCFs. "
                                 "Split it, for example one file per chromosome (bcftools view -r), and submit the parts.")
            ref, alts = columns[3], columns[4].split(",")
            unreadable = [allele for allele in (ref, *alts) if not BASES.fullmatch(allele)]
            if unreadable and all(AMBIGUOUS.fullmatch(allele) for allele in unreadable):
                ambiguous += 1
                if len(ambiguous_examples) < SKIPPED_EXAMPLES:
                    position = int(columns[1]) if columns[1].isdigit() else columns[1]
                    ambiguous_examples.append({"line": number, "contig": columns[0], "position": position,
                                               "ref": ref[:20], "alt": columns[4][:20]})
                continue
            if unreadable:
                shown = next(a for a in unreadable if not AMBIGUOUS.fullmatch(a))
                shown = shown if len(shown) <= 20 else shown[:20] + "..."
                raise ValueError(f"Unsupported allele {shown!r} at line {number}; submit sequence-resolved "
                                 "small variants (no gVCF, symbolic SV, or spanning '*')")
            if len(set(alts)) != len(alts) or ref.upper() in [a.upper() for a in alts]:
                raise ValueError(f"Duplicate/reference ALT at VCF line {number}")
            if not columns[1].isdigit() or not 1 <= int(columns[1]) <= lengths[contig] - len(ref) + 1:
                raise ValueError(f"Out-of-bounds VCF position at line {number}")
            if samples:
                keys = columns[8].split(":")
                if len(keys) != len(set(keys)):
                    raise ValueError(f"Duplicate FORMAT fields at line {number}")
                for value in columns[9:]:
                    values = value.split(":")
                    if len(values) > len(keys):
                        raise ValueError(f"Malformed FORMAT values at line {number}")
                    if "GT" in keys and len(values) > keys.index("GT"):
                        gt = values[keys.index("GT")]
                        if not re.fullmatch(r"(?:\.|\d+)(?:[/|](?:\.|\d+))*", gt):
                            raise ValueError(f"Malformed genotype at line {number}")
                        if any(int(a) > len(alts) for a in re.split(r"[/|]", gt) if a != "."):
                            raise ValueError(f"Genotype allele index exceeds ALT count at line {number}")
            columns[0] = contig
            columns[3], columns[4] = ref.upper(), ",".join(a.upper() for a in alts)
            info = [v for v in columns[7].split(";") if not stale_annotation(v.split("=", 1)[0])]
            columns[7] = ";".join(info) or "."
            out.write("\t".join(columns) + "\n")
            records += 1
    if not header:
        raise ValueError("VCF has no #CHROM header")
    if require_records and not submitted:
        raise ValueError(NO_RECORDS.format(name="The VCF"))
    if submitted and not records:
        raise ValueError("Every VCF record uses IUPAC ambiguity codes; none can be annotated")
    return {"input_records": submitted, "annotatable_records": records,
            "ambiguous_records": {"count": ambiguous, "examples": ambiguous_examples},
            "samples": samples, "has_ad": ad,
            "assembly_evidence": sorted(set(assembly_evidence)), "assembly_declared_by_user": assembly}


def normalize_vcf(source, fasta, output, work, prefix="normalize"):
    with pysam.VariantFile(str(source)) as vcf:
        ad = "AD" in vcf.header.formats
    normalized = work / f"{prefix}.bcf"
    args, withheld = norm_args(reference=fasta, old_rec_tag="EUK_OLD", has_ad=ad)
    # record_payload reads EUK_OLD and the tables report AD, so neither flag may
    # be dropped here the way the human path degrades.
    if withheld:
        raise ValueError(f"bcftools {version_label()} is too old to normalize: {'; '.join(withheld)}")
    receipt = run_tool(args + ["-Ob", "-o", normalized, source], work, prefix)
    ordered = work / f"{prefix}_sorted.bcf"
    sort_uppercase(normalized, ordered, work, f"{prefix}_sort")
    normalized.unlink()
    run_tool(["bcftools", "index", "--csi", ordered], work, f"{prefix}_sorted_index")
    # Once left-aligned, one allele listed in several representations collides
    # (Ensembl's and EVA's indels do). The first record is kept; the caller decides
    # whether a collision is acceptable. bcftools' summary line does not count
    # these removals, so the indexes do.
    run_tool(["bcftools", "norm", "-d", "exact", "-Oz", "-o", output, ordered], work, f"{prefix}_dedupe")
    run_tool(["bcftools", "index", "--csi", output], work, f"{prefix}_index")
    before, after = indexed_records(ordered, work, f"{prefix}_count"), indexed_records(output, work, f"{prefix}_count")
    ordered.unlink()
    Path(f"{ordered}.csi").unlink(missing_ok=True)
    return {**receipt, "records": after, "duplicates_removed": before - after}


def indexed_records(path, work, name):
    run_tool(["bcftools", "index", "--nrecords", path], work, name)
    return int((work / f"{name}.stdout").read_text().split()[0])


def sort_uppercase(source, output, work, name):
    """`bcftools view | uppercase REF/ALT | bcftools sort`, logged like run_tool.

    bcftools norm takes the bases it pads and shifts an indel with from the
    reference FASTA as written, so a soft-masked reference (NCBI's Arabidopsis
    is) leaves `t  tC` beside the uppercase calls around it. Lowercase alleles
    would escape the duplicate check and change the variant key, so they are
    uppercased before sorting, the way canonicalize_vcf uppercases the input.
    """
    view_log, sort_log = work / f"{name}_view.log", work / f"{name}.log"
    with open(view_log, "wb") as view_errors, open(sort_log, "wb") as sort_errors:
        view = subprocess.Popen(["bcftools", "view", "-Ov", str(source)], stdout=subprocess.PIPE, stderr=view_errors)
        sort = subprocess.Popen(["bcftools", "sort", "-Ob", "-o", str(output), "-T", str(work / name), "-"],
                                stdin=subprocess.PIPE, stderr=sort_errors)
        try:
            for line in view.stdout:
                if line[:1] != b"#":
                    fields = line.split(b"\t", 5)
                    if len(fields) == 6 and not (fields[3].isupper() and fields[4].isupper()):
                        fields[3], fields[4] = fields[3].upper(), fields[4].upper()
                        line = b"\t".join(fields)
                sort.stdin.write(line)
            sort.stdin.close()
            view_status = view.wait(timeout=settings.eukaryote_tool_timeout)
            sort_status = sort.wait(timeout=settings.eukaryote_tool_timeout)
        except (BrokenPipeError, subprocess.TimeoutExpired) as exc:
            view.kill()
            sort.kill()
            raise ValueError(f"{name} failed; check the {name} tool log") from exc
    if view_status or sort_status:
        raise ValueError(f"{name} failed; check the {name} tool log")
    return {"command": ["bcftools", "view", str(source), "|", "uppercase REF/ALT", "|", "bcftools", "sort"],
            "log": sort_log.name}


def parse_ann(values):
    annotations = []
    for value in values or ():
        fields = value.split("|")
        if len(fields) != 16:
            raise ValueError("SnpEff returned an invalid ANN record")
        annotation = dict(zip(ANN_FIELDS, fields))
        if "ERROR_" in annotation["warnings"]:
            raise ValueError(f"SnpEff could not annotate a variant: {annotation['warnings']}")
        annotation["consequences"] = annotation.pop("consequence").split("&")
        annotations.append(annotation)
    return annotations


def clean_json(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, (list, tuple)):
        return [clean_json(v) for v in value]
    if isinstance(value, dict):
        return {k: clean_json(v) for k, v in value.items()}
    return value


def record_payload(record, assembly, samples):
    annotations = parse_ann(record.info.get("ANN", ()))
    if not annotations:
        raise ValueError(f"Missing SnpEff annotation at {record.contig}:{record.pos}")
    # Default view chooses impact first, then stable identifiers; all consequences survive.
    representative = min(annotations, key=lambda a: (IMPACT_ORDER.get(a["impact"], 4), a["gene_id"], a["transcript"]))
    calls = {}
    raw = str(record).rstrip("\n").split("\t")
    formats = raw[8].split(":") if len(raw) > 8 else []
    for ordinal, name in enumerate(samples):
        call = record.samples[name]
        alleles = call.get("GT") or ()
        raw_values = raw[9 + ordinal].split(":")
        gt_index = formats.index("GT") if "GT" in formats else None
        gt = raw_values[gt_index] if gt_index is not None and gt_index < len(raw_values) else None
        calls[name] = {"genotype": gt, "ploidy": len(alleles) or None,
                       "dosage": sum(a == 1 for a in alleles), "missing_alleles": sum(a is None for a in alleles),
                       "phased": call.phased, "depth": call.get("DP"), "genotype_quality": call.get("GQ"),
                       "allele_depth": call.get("AD"), "phase_set": call.get("PS")}
    alt = record.alts[0]
    original = record.info.get("EUK_OLD")
    # HTSlib splits commas even inside the old-record tag's ALT list.
    if isinstance(original, tuple):
        original = ",".join(original)
    key = ":".join(map(str, (assembly, record.contig, record.pos, record.ref, alt)))
    return clean_json({"key": hashlib.sha256(key.encode()).hexdigest(), "contig": record.contig,
                       "position": record.pos, "end": record.stop, "ref": record.ref, "alt": alt,
                       "id": record.id, "qual": record.qual, "filter": list(record.filter),
                       "gene": representative["gene"], "impact": representative["impact"],
                       "consequence": " & ".join(representative["consequences"]),
                       "transcript": representative["transcript"], "annotations": annotations, "calls": calls,
                       "info": dict(record.info), "original_record": original,
                       # A catalogue's own identifier (EVA's rs ID, <source>_RS), lifted out of
                       # INFO so the table can show a known variant without its detail.
                       "known": sorted({str(value) for name, value in record.info.items()
                                        if name.endswith("_RS") and value not in (None, "")}) or None})


def publish_tables(vcf_path, work, reference, receipt, gene_models=None, pipeline_version=PIPELINE_VERSION):
    """Build a result's tables, summaries and genome map in `work` and write its manifest.

    The table, the map and every saved filter read the Parquet tables (see
    variants.eukaryote_tables); the summaries here are what the page shows before
    anyone filters. Returns the manifest."""
    built = build_tables(vcf_path, work, reference["assembly_accession"], reference["contigs"])
    tallies = built["tallies"]
    write_json(work / "density.json", built["density"])
    write_json(work / "genes.json", tallies["gene"])
    total = built["total"]
    manifest = {"schema_version": 2, "pipeline_version": pipeline_version,
                "reference": reference, "samples": built["samples"], "total": total, "page_size": PAGE_SIZE,
                "pages": -(-total // PAGE_SIZE),
                "counts": {"impact": tallies["impact"], "consequence": tallies["consequence"], "contig": tallies["contig"]},
                "warnings": tallies["warning"], "filters": {}, "receipt": {**receipt, "research_use_notice": RESEARCH_USE_NOTICE},
                "research_use_notice": RESEARCH_USE_NOTICE, "tables": built["tables"],
                "files": {"vcf": "annotated.vcf.gz", "index": "annotated.vcf.gz.csi", "density": "density.json", "genes": "genes.json"}}
    if gene_models is not None:
        write_map(work, gene_models, built["hits"])
        manifest["files"].update({"genome_map": "genome_map.json", "reference_genes": "reference_genes.json"})
    checked = list(manifest["files"].values()) + [name for names in built["tables"]["parts"].values() for name in names]
    checked.append(built["tables"]["genes"])
    manifest["checksums"] = {name: sha256(work / name) for name in checked}
    write_json(work / "manifest.json", manifest)
    return manifest


def progress(job_id, percent, step):
    try:
        rails_client.update_progress(job_id, percent, step)
    except Exception:
        log.warning("Could not report progress for %s", job_id, exc_info=True)


def run(req):
    try:
        upload_dir = Path(settings.uploads_dir).resolve() / req.job_id
        source = safe_path(req.vcf_file_path, upload_dir)
        destination = upload_dir / "eukaryote"
        with file_lock(upload_dir / ".eukaryote.lock"):
            progress(req.job_id, 10, "Validating reference bundle")
            bundle, digest = verify_bundle(req.bundle_manifest, req.bundle_digest)
            bundle_dir = Path(req.bundle_manifest).parent
            signature = {"input_sha256": sha256(source), "bundle_digest": digest, "sources": sorted(set(req.sources))}
            if (destination / "manifest.json").exists():
                previous = read_json(destination / "manifest.json")
                if previous["receipt"]["inputs"] != signature:
                    raise ValueError("Existing result has different inputs; create a new submission")
                for name, checksum in previous["checksums"].items():
                    if sha256(safe_path(destination / name, destination)) != checksum:
                        raise ValueError("Completed result artifact checksum failed")
                return PipelineResult(job_id=req.job_id, success=True, artifacts={"eukaryote_manifest": str(destination / "manifest.json")})
            work = Path(tempfile.mkdtemp(prefix=".eukaryote_", dir=upload_dir))
            versions = tool_versions(work)
            if versions["snpeff_sha256"] != bundle["tool_versions"]["snpeff_sha256"]:
                raise ValueError("SnpEff version changed; prepare a new reference bundle")
            progress(req.job_id, 20, "Checking VCF contigs and genotypes")
            canonical = work / "canonical.vcf"
            try:
                preflight = canonicalize_vcf(source, canonical, bundle["aliases"], bundle["contigs"],
                                             bundle["assembly_accession"],
                                             tuple(f"{catalog['name']}_" for catalog in bundle["sources"]),
                                             req.max_records, require_records=True)
            except TRUNCATION_ERRORS as exc:
                # Python's gzip reads to the end and raises where a cut-short file stops.
                raise ValueError(incomplete_message("The VCF")) from exc
            progress(req.job_id, 35, "Normalizing variants against the selected reference")
            normalized = work / "normalized.vcf.gz"
            normalization = normalize_vcf(canonical, bundle_dir / "reference.fa", normalized, work)
            normalized_records = normalization["records"]
            # A sites-only file loses nothing when a repeated allele is kept once. With
            # samples, the copies carry calls that cannot be merged without a choice
            # the submitter has to make, so the file is refused before SnpEff runs.
            repeated = normalization["duplicates_removed"]
            if repeated and preflight["samples"]:
                raise ValueError(f"Duplicate normalized allele: {repeated:,} {'record repeats' if repeated == 1 else 'records repeat'} "
                                 "an allele already called at the same position once normalized; combine duplicate calls before submitting")
            with pysam.VariantFile(str(normalized)) as vcf:
                if list(vcf.header.samples) != preflight["samples"]:
                    raise ValueError("Normalization changed the sample columns")
            progress(req.job_id, 50, "Predicting transcript consequences with SnpEff")
            effect_vcf = work / "effects.vcf"
            effects = run_tool(java("snpeff") + ["ann", "-noLog", "-noDownload", "-noStats", "-noLof",
                "-c", bundle_dir / "snpeff.config", "-dataDir", bundle_dir / "data", bundle["database"], normalized],
                work, "snpeff", effect_vcf)
            requested = set(req.sources)
            known = {s["name"] for s in bundle["sources"]}
            if requested - known:
                raise ValueError("Requested annotation source is not part of this reference bundle")
            source_receipts = []
            current = effect_vcf
            for catalog in bundle["sources"]:
                if catalog["name"] not in requested:
                    source_receipts.append({"name": catalog["name"], "status": "not_selected"})
                    continue
                progress(req.job_id, 65, f"Adding {CATALOG_LABELS.get(catalog['name'], catalog['name'])} annotations with SnpSift")
                output = work / f"enriched_{catalog['name']}.vcf"
                # A catalogue is optional (config/variant_annotation_tools.yml): when
                # SnpSift fails, the job finishes without it and the receipt says so,
                # so its column reads "not added", never "no match". A catalogue file
                # missing from the bundle still fails, at verify_bundle above.
                try:
                    command = run_tool(java("snpsift") + ["annotate", "-noLog", "-noDownload", "-noId", "-info", ",".join(catalog["fields"]),
                        "-name", f"{catalog['name']}_", bundle_dir / catalog["path"], current], work, f"snpsift_{catalog['name']}", output)
                except ValueError as exc:
                    log.warning("Eukaryote VCF job %s: catalogue %s not added: %s", req.job_id, catalog["name"], exc)
                    output.unlink(missing_ok=True)
                    source_receipts.append({"name": catalog["name"], "status": "failed", "version": catalog["version"],
                                            "reason": str(exc), "log": f"snpsift_{catalog['name']}.log"})
                    continue
                source_receipts.append({"name": catalog["name"], "status": "complete", "version": catalog["version"],
                                        "fields": catalog["fields"], "match_method": "exact_normalized", **command})
                current = output
            if any(receipt["status"] == "complete" for receipt in source_receipts):
                versions["snpsift_sha256"] = sha256(settings.snpsift_jar)
            output = work / "annotated.vcf.gz"
            run_tool(["bcftools", "view", "-Oz", "-o", output, current], work, "compress")
            run_tool(["bcftools", "index", "--csi", output], work, "index")
            reference = {"assembly_accession": bundle["assembly_accession"], "annotation_release": bundle["annotation_release"],
                         "bundle_digest": digest, "organism": bundle["metadata"]["organism"], "contigs": bundle["contigs"]}
            receipt = {"inputs": signature, "tools": versions, "validation": preflight, "normalization": normalization,
                       "consequences": effects, "sources": source_receipts,
                       "genotypes": "Normalized GT and per-ALT dosage; original multiallelic calls remain in the input VCF",
                       "representative_policy": "impact, gene_id, transcript_id; filters evaluate all transcripts"}
            progress(req.job_id, 85, "Building variant tables and genome summaries")
            spec = bundle['request']['preparation']
            fmt = spec.get('annotation_format', 'gff3')
            annotation = bundle_dir / 'data' / bundle['database'] / ('genes.gff' if fmt == 'gff3' else 'genes.gtf')
            models = reference_genes(annotation, fmt)
            summary = publish_tables(output, work, reference, receipt, gene_models=models)
            if summary["total"] != normalized_records or summary["samples"] != preflight["samples"]:
                raise ValueError("Annotation changed variant counts or sample columns")
            for transient in (canonical, effect_vcf, normalized, Path(str(normalized) + ".csi")):
                transient.unlink(missing_ok=True)
            for enriched in work.glob("enriched_*.vcf"):
                enriched.unlink()
            work.rename(destination)
            return PipelineResult(job_id=req.job_id, success=True, artifacts={"eukaryote_manifest": str(destination / "manifest.json")})
    except Exception as exc:
        log.exception("Eukaryote VCF job %s failed", req.job_id)
        return PipelineResult(job_id=req.job_id, success=False, error=str(exc))


def result_manifest(job_id, manifest_path):
    """The published manifest a request names, refused unless it is this job's own."""
    upload_dir = Path(settings.uploads_dir).resolve() / job_id
    path = safe_path(manifest_path, upload_dir)
    if path.parent.name != "eukaryote" or path.name != "manifest.json":
        raise ValueError("Not a published variant result")
    return path


def detail(tables, ordinal):
    """One variant's full record, read from the indexed annotated VCF: every
    transcript annotation, every sample call and INFO, as record_payload builds it."""
    located = tables.locate(ordinal)
    if located is None:
        raise ValueError("Variant is out of range")
    contig, position, ref, alt = located
    manifest = tables.manifest
    vcf_path = safe_path(tables.base / manifest["files"]["vcf"], tables.base)
    with pysam.VariantFile(str(vcf_path)) as vcf:
        samples = list(vcf.header.samples)
        for record in vcf.fetch(contig, position - 1, position):
            if record.pos == position and record.ref == ref and (record.alts or (None,))[0] == alt:
                row = record_payload(record, manifest["reference"]["assembly_accession"], samples)
                row["ordinal"] = int(ordinal)
                return row
    raise LookupError("The variant's record is missing from the annotated VCF")


def export(job_id, manifest_path, selection_id, filters):
    """Write the annotated records a saved filter keeps as exports/selection_<id>.vcf.gz
    with its CSI index. Records keep VCF order; the file is published only once whole."""
    from variants.eukaryote_tables import open_result
    path = result_manifest(job_id, manifest_path)
    tables = open_result(path)
    base = path.parent
    exports = base / "exports"
    exports.mkdir(exist_ok=True)
    destination = exports / f"selection_{int(selection_id)}.vcf.gz"
    with file_lock(exports / f".selection_{int(selection_id)}.lock"):
        if destination.exists() and Path(str(destination) + ".csi").exists():
            return {"success": True, "path": str(destination)}
        vcf_path = safe_path(base / tables.manifest["files"]["vcf"], base)
        if sha256(vcf_path) != tables.manifest["checksums"][tables.manifest["files"]["vcf"]]:
            raise ValueError("Annotated VCF checksum failed")
        wanted = iter(tables.selected_ordinals(filters))
        target = next(wanted, None)
        partial = exports / f".selection_{int(selection_id)}.vcf.gz"
        with pysam.VariantFile(str(vcf_path)) as source, pysam.VariantFile(str(partial), "wz", header=source.header) as sink:
            for ordinal, record in enumerate(source):
                if target is None:
                    break
                if ordinal == target:
                    sink.write(record)
                    target = next(wanted, None)
        if target is not None:
            raise ValueError("The annotated VCF ended before the filtered records did")
        run_tool(["bcftools", "index", "--csi", partial], exports, f"selection_{int(selection_id)}_index")
        Path(str(partial) + ".csi").rename(str(destination) + ".csi")
        partial.rename(destination)
        return {"success": True, "path": str(destination)}


def upgrade(job_id, manifest_path):
    """Give a result published before the tables (schema 1: JSON pages) its tables, in
    place, from its own annotated VCF. The annotation is not rerun, so the receipt and
    pipeline version stay. The old pages/ and details/ are left for an operator to
    remove (`rake variants:eukaryote:prune_json`). Returns the manifest path."""
    path = result_manifest(job_id, manifest_path)
    upload_dir = path.parent.parent
    with file_lock(upload_dir / ".eukaryote.lock"):
        manifest = read_json(path)
        if manifest.get("schema_version") == 2:
            return str(path)
        if manifest.get("schema_version") != 1:
            raise ValueError("Unsupported result format")
        base = path.parent
        vcf_path = safe_path(base / manifest["files"]["vcf"], base)
        if sha256(vcf_path) != manifest["checksums"][manifest["files"]["vcf"]]:
            raise ValueError("Annotated VCF checksum failed")
        models = None
        if "reference_genes" in manifest["files"]:
            models = read_json(safe_path(base / manifest["files"]["reference_genes"], base))
        work = Path(tempfile.mkdtemp(prefix=".tables_", dir=base))
        try:
            for name in ("annotated.vcf.gz", "annotated.vcf.gz.csi"):
                (work / name).symlink_to(base / manifest["files"]["vcf" if name.endswith(".gz") else "index"])
            upgraded = publish_tables(work / "annotated.vcf.gz", work, manifest["reference"], manifest["receipt"],
                                      gene_models=models, pipeline_version=manifest["pipeline_version"])
            if upgraded["total"] != manifest["total"] or upgraded["samples"] != manifest["samples"]:
                raise ValueError("Rebuilt tables do not match the published result")
            if upgraded["counts"]["impact"] != manifest["counts"]["impact"]:
                raise ValueError("Rebuilt tables count impacts differently from the published result")
            # Keep what the first build recorded about the file; only the layout changes.
            upgraded["receipt"] = manifest["receipt"]
            upgraded["filters"] = manifest.get("filters", {})
            write_json(work / "manifest.json", upgraded)
            shutil.rmtree(base / "tables", ignore_errors=True)
            (work / "tables").rename(base / "tables")
            for name in ("density.json", "genes.json", "genome_map.json", "reference_genes.json"):
                if (work / name).exists():
                    os.replace(work / name, base / name)
            if (work / "map_genes").is_dir():
                retired = base / ".map_genes_retired"
                shutil.rmtree(retired, ignore_errors=True)
                if (base / "map_genes").exists():
                    (base / "map_genes").rename(retired)
                (work / "map_genes").rename(base / "map_genes")
                shutil.rmtree(retired, ignore_errors=True)
            os.replace(work / "manifest.json", path)
        finally:
            shutil.rmtree(work, ignore_errors=True)
        return str(path)
