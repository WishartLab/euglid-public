"""Import one exact NCBI assembly into immutable, resumable reference inputs.

This module only writes files. Rails creates the registry entry and sends the
returned descriptor through the existing protein-validated reference builder.
"""
from __future__ import annotations

import json
import re
import shutil
import stat
import tempfile
import zipfile
from collections import defaultdict
from pathlib import Path

import pysam
from Bio.Data import CodonTable

from config import settings
from schemas import VariantReferenceImportResult, VariantReferencePreparation
from variants.eukaryote_io import bundle_root, file_lock, java, read_json, run_tool, safe_path, sha256, write_json
from variants.eukaryote_reference import gff3_attributes, sequence_aliases


def camel_keys(value):
    """A report's keys in camelCase, however NCBI spelled them.

    The data package's `assembly_data_report.jsonl` is camelCase (`annotationInfo`,
    `taxId`), and so was `datasets summary genome` until Datasets 18.33 printed
    snake_case (`annotation_info`, `tax_id`). Read as camelCase, that summary had
    no annotation release and refused every assembly before downloading it.
    """
    if isinstance(value, dict):
        return {re.sub(r"_([a-z0-9])", lambda m: m[1].upper(), key): camel_keys(item)
                for key, item in value.items()}
    if isinstance(value, list):
        return [camel_keys(item) for item in value]
    return value


def one_report(path, accession):
    with open(path) as stream:
        rows = [camel_keys(json.loads(line)) for line in stream if line.strip()]
    matches = [row for row in rows if row.get("accession") == accession]
    if len(matches) != 1:
        raise ValueError(f"NCBI did not return exactly one report for {accession}; no assembly substitution is allowed")
    return matches[0]


def annotation_identity(report):
    annotation = report.get("annotationInfo") or {}
    provider = annotation.get("provider")
    name = annotation.get("name")
    date = annotation.get("releaseDate")
    if not provider or not (name or date):
        raise ValueError("NCBI has no identifiable annotation release; use an annotated assembly or a manual SPEC")
    release = name or f"{provider} annotation"
    if date and date not in release:
        release += f" ({date})"
    return provider, release


def taxonomy_report(taxonomy_id, work):
    run_tool(["datasets", "summary", "taxonomy", "taxon", str(taxonomy_id), "--as-json-lines"], work, "taxonomy")
    with open(work / "taxonomy.stdout") as stream:
        rows = [json.loads(line).get("taxonomy", {}) for line in stream if line.strip()]
    matches = [row for row in rows if int(row.get("tax_id", 0)) == taxonomy_id]
    if len(matches) != 1:
        raise ValueError("NCBI taxonomy did not resolve the exact organism")
    taxon = matches[0]
    parents = {int(value) for value in taxon.get("parents", [])}
    if taxonomy_id == 9606 or 9606 in parents:
        raise ValueError("Human references belong to the Human VCF pipeline")
    if 2759 not in parents and taxonomy_id != 2759:
        raise ValueError("The requested assembly is not an NCBI eukaryote")
    return taxon


def extract_package(archive, destination):
    """Reject escaping paths, duplicate entries, and symlinks before extracting."""
    destination = destination.resolve()
    seen = set()
    with zipfile.ZipFile(archive) as package:
        for member in package.infolist():
            target = (destination / member.filename).resolve()
            if (not target.is_relative_to(destination) or "\\" in member.filename
                    or stat.S_ISLNK(member.external_attr >> 16) or target in seen):
                raise ValueError("NCBI package contains an unsafe or duplicate path")
            seen.add(target)
        package.extractall(destination)


def unique_file(root, pattern):
    matches = [path for path in root.rglob(pattern) if path.is_file()]
    if len(matches) != 1:
        raise ValueError(f"NCBI package must contain exactly one {pattern}; found {len(matches)}")
    return matches[0]


# SnpEff's codon order, which its own tables use; any order would parse.
# Shared sequences named in an EVA source built from another assembly version; more
# are counted (goat shares 8,340, and the VCF form shows the description).
SHARED_NAMED = 12
BASES = "TCAG"
ALL_CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]


def ncbi_table_definition(table):
    """An NCBI code as a SnpEff table definition, starts marked with `+`."""
    starts = set(table.start_codons)
    return ", ".join(
        f"{codon}/{table.forward_table.get(codon, '*')}{'+' if codon in starts else ''}"
        for codon in ALL_CODONS
    )


def code_names(code_ids, custom=None):
    """Match NCBI codes to the installed SnpEff tables by all 64 codons and starts.

    Names differ between tools. Where no installed table matches exactly, NCBI's
    own definition is written into the bundle as `NCBI_<code>` (collected in
    `custom`): SnpEff's Yeast_Mitochondrial differs from NCBI code 3 in one start
    codon, which made every fungus with a mitochondrion unbuildable here. Codes
    whose stop codons are context-dependent still need a manually reviewed SPEC,
    since no codon table can express them.
    """
    if not settings.snpeff_config or not Path(settings.snpeff_config).is_file():
        raise ValueError("SNPEFF_CONFIG must point to the installed SnpEff configuration")
    available = []
    for name, definition in re.findall(r"^codon\.([A-Za-z][A-Za-z0-9_]*)\s*[:=]\s*(.+)$",
                                       Path(settings.snpeff_config).read_text(), re.M):
        entries = re.findall(r"([ACGT]{3})/([A-Z*])(\+?)", definition)
        available.append((name, {codon: aa for codon, aa, _ in entries},
                          {codon for codon, _, start in entries if start}))
    names = {}
    for code_id in sorted(code_ids):
        table = CodonTable.unambiguous_dna_by_id.get(code_id)
        if table is None or set(table.stop_codons) & set(table.forward_table):
            raise ValueError(f"Genetic code {code_id} requires a manually reviewed SPEC")
        expected = dict(table.forward_table) | {codon: "*" for codon in table.stop_codons}
        matches = [name for name, codons, starts in available
                   if codons == expected and starts == set(table.start_codons)]
        if matches:
            names[code_id] = sorted(matches)[0]
        elif custom is not None:
            names[code_id] = f"NCBI_{code_id}"
            custom[names[code_id]] = ncbi_table_definition(table)
        else:
            raise ValueError(f"No exact SnpEff translation table for NCBI genetic code {code_id}; use a manually reviewed SPEC")
    return names


def descriptor(report, taxon, files):
    organism = report.get("organism") or {}
    provider, release = annotation_identity(report)
    primary = taxon.get("genetic_code", {}).get("primary", {}).get("id")
    if not primary:
        raise ValueError("NCBI taxonomy has no nuclear genetic code; use a manual SPEC")
    primary = int(primary)
    pysam.faidx(str(files["fasta"]))
    with pysam.FastaFile(str(files["fasta"])) as fasta:
        lengths = dict(zip(fasta.references, fasta.lengths))
    aliases = sequence_aliases(files["sequence_report"], lengths)
    codes = defaultdict(set)
    with open(files["annotation"]) as stream:
        for number, line in enumerate(stream, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Malformed GFF3 at line {number}")
            if fields[2] != "CDS":
                continue
            contig = aliases.get(fields[0])
            if not contig:
                raise ValueError(f"Unknown CDS contig at GFF3 line {number}")
            # NCBI GFF3 omits transl_table only for the universal table (1).
            code = gff3_attributes(fields[8]).get("transl_table", "1")
            if not code.isdigit():
                raise ValueError(f"Invalid transl_table at GFF3 line {number}")
            codes[contig].add(int(code))
    if not codes:
        raise ValueError("NCBI annotation has no coding sequences for protein validation")
    conflicts = [contig for contig, values in codes.items() if len(values) != 1]
    if conflicts:
        raise ValueError(f"Conflicting genetic codes on contigs {', '.join(conflicts[:5])}; use a manual SPEC")
    custom = {}
    names = code_names({primary} | {code for values in codes.values() for code in values}, custom)
    preparation = VariantReferencePreparation(
        organism=organism.get("organismName", ""), taxonomy_id=int(organism["taxId"]),
        annotation_provider=provider, nuclear_code=names[primary],
        codon_tables={contig: names[next(iter(values))] for contig, values in codes.items()
                      if next(iter(values)) != primary},
        custom_codon_tables=custom,
        **{key: str(path) for key, path in files.items()},
    )
    return preparation, release


def eva_source(report, files, work):
    """(EVA's release for the paired GenBank assembly as a catalogue source, or
    None; a line saying which, for the administrator who asked for it). When EVA
    has no release for the paired assembly but has one for another version of it,
    that release is used on the sequences the two versions share (eva_catalog)."""
    from .eva_catalog import EVA_RELEASE, FIELDS, contig_accessions, convert, download, find_release
    from .eukaryote_reference import sequence_accessions, sequence_aliases

    gca = report.get("pairedAccession")
    if not gca or not str(gca).startswith("GCA_"):
        return None, f"not attached: NCBI pairs no GenBank assembly with {report['accession']}"
    try:
        url, md5, found = find_release(gca, taxonomy_id=int(report.get("organism", {}).get("taxId", 0)))
    except LookupError as error:
        return None, f"not attached: {error}"
    directory = work / "eva"
    directory.mkdir()
    raw = download(url, md5, directory / url.rsplit("/", 1)[-1])
    with pysam.FastaFile(str(files["fasta"])) as fasta:
        lengths = dict(zip(fasta.references, fasta.lengths))
    aliases = sequence_aliases(files["sequence_report"], lengths)
    labels = {}
    if found != gca:
        # Another version of the assembly: only the sequences both have, by accession.
        accessions = sequence_accessions(files["sequence_report"], aliases)
        header = contig_accessions(raw)
        aliases = {name: accessions[accession] for name, accession in header.items() if accession in accessions}
        shared = sorted({accession for accession in header.values() if accession in accessions})
        labels["unknown_contig"] = f"on a sequence {gca} does not share"
    converted = directory / "eva_catalogue.vcf"
    counts = convert(raw, files["fasta"], aliases, converted)
    raw.unlink()
    left_out = ", ".join(f"{n:,} {labels.get(k, k.replace('_', ' '))}"
                         for k, n in counts.items() if k != "kept" and n)
    if not counts["kept"]:
        shutil.rmtree(directory)
        return None, f"not attached: no record of {url.rsplit('/', 1)[-1]} matched this assembly ({left_out})"
    version = f"EVA {EVA_RELEASE.replace('_', ' ')}, {found}"
    if found == gca:
        description = f"European Variation Archive clustered variants for {gca} (the paired GenBank assembly)"
        note = f"attached: {version}, {counts['kept']:,} variants"
    else:
        named = len(shared) <= SHARED_NAMED
        plural = "" if len(shared) == 1 else "s"
        description = (f"European Variation Archive clustered variants for {found}, another version of the "
                       f"paired GenBank assembly {gca}, which EVA has no release for; only the sequences the "
                       f"two share are used, matched by accession ("
                       + (", ".join(shared) if named else f"{len(shared):,} sequence{plural}") + ")")
        note = (f"attached: {version} (no release for the paired {gca}; {len(shared):,} shared "
                f"sequence{plural}" + (f": {', '.join(shared)}" if named else "")
                + f"), {counts['kept']:,} variants")
    return {
        "file": converted, "name": "eva", "version": version,
        "assembly_accession": report["accession"], "fields": FIELDS,
        "description": f"{description}: {counts['kept']:,} kept" + (f"; left out {left_out}" if left_out else ""),
    }, note


def import_reference(req):
    root = bundle_root() / "inputs"
    root.mkdir(parents=True, exist_ok=True)
    destination = root / f"import_{req.bundle_id}"
    # Defaults left out, so an import recorded before a field existed still
    # matches its own receipt.
    identity = req.model_dump(mode="json", exclude_defaults=True)
    with file_lock(root / f".import_{req.bundle_id}.lock"):
        receipt_path = destination / "import.json"
        if (destination / "pruned.json").exists():
            raise ValueError("This import's package was deleted after its bundle was published; "
                             "rebuild with REBUILD=1, which makes a new bundle and a new import")
        if receipt_path.exists():
            receipt = read_json(receipt_path)
            if receipt["request"] != identity:
                raise ValueError("This import ID already belongs to a different assembly")
            for name, checksum in receipt["checksums"].items():
                if sha256(safe_path(destination / name, destination)) != checksum:
                    raise ValueError(f"Downloaded reference input changed: {name}")
            return VariantReferenceImportResult.model_validate(read_json(destination / "result.json"))
        if destination.exists():
            raise ValueError("Incomplete published input directory; inspect it before creating a new bundle")
        if not shutil.which("datasets"):
            raise ValueError("Install NCBI Datasets CLI on the bioservice host")
        java("snpeff")  # Fail before downloading a large genome when tools are absent.
        if not shutil.which("bcftools"):
            raise ValueError("Install bcftools on the bioservice host")
        work = Path(tempfile.mkdtemp(prefix=f".import_{req.bundle_id}_", dir=root))
        # A retry downloads into a fresh work directory, so a failed one keeps only
        # the logs its error points at; a mammal's package is several gigabytes.
        try:
            accession = req.assembly_accession
            run_tool(["datasets", "summary", "genome", "accession", accession,
                      "--assembly-version", "all", "--as-json-lines"], work, "assembly")
            report = one_report(work / "assembly.stdout", accession)
            annotation_identity(report)
            taxonomy_id = int(report.get("organism", {}).get("taxId", 0))
            if not taxonomy_id:
                raise ValueError("NCBI assembly report has no taxonomy ID")
            taxon = taxonomy_report(taxonomy_id, work)
            primary = taxon.get("genetic_code", {}).get("primary", {}).get("id")
            if not primary:
                raise ValueError("NCBI taxonomy has no nuclear genetic code; use a manual SPEC")
            code_names({int(primary)}, {})
            archive = work / "package.zip"
            run_tool(["datasets", "download", "genome", "accession", accession,
                      "--assembly-version", "all", "--include", "genome,gff3,protein,seq-report",
                      "--no-progressbar", "--filename", archive], work, "download")
            package = work / "package"
            extract_package(archive, package)
            report = one_report(unique_file(package, "assembly_data_report.jsonl"), accession)
            if int(report.get("organism", {}).get("taxId", 0)) != taxonomy_id:
                raise ValueError("Downloaded package taxonomy differs from the requested assembly")
            directories = [path for path in package.rglob(accession) if path.is_dir()]
            if len(directories) != 1:
                raise ValueError("NCBI package does not contain a unique directory for the exact assembly")
            assembly = directories[0]
            files = {"fasta": unique_file(assembly, "*_genomic.fna"),
                     "annotation": unique_file(assembly, "genomic.gff"),
                     "proteins": unique_file(assembly, "protein.faa"),
                     "sequence_report": unique_file(assembly, "sequence_report.jsonl")}
            preparation, release = descriptor(report, taxon, files)
            catalogue = known_variants = None
            if req.known_variants == "eva":
                catalogue, known_variants = eva_source(report, files, work)
                if catalogue:
                    files["eva"] = catalogue.pop("file")
            # Descriptor paths refer to the atomically published directory, never a
            # transient work directory. A retry reuses this exact downloaded package.
            prepared = preparation.model_dump(mode="json")
            if catalogue:
                prepared["sources"].append({**catalogue, "path": str(destination / files["eva"].relative_to(work))})
            for key, path in files.items():
                if key == "eva":
                    continue
                prepared[key] = str(destination / path.relative_to(work))
            result = {"success": True, "annotation_release": release, "preparation": prepared,
                      "known_variants": known_variants}
            write_json(work / "bundle.json", prepared)
            write_json(work / "result.json", result)
            archive.unlink()  # The extracted inputs are retained; no duplicate archive.
            write_json(work / "import.json", {"request": identity,
                       "checksums": {str(path.relative_to(work)): sha256(path)
                                     for path in [*files.values(), work / "bundle.json", work / "result.json",
                                                  work / "taxonomy.stdout", unique_file(package, "assembly_data_report.jsonl")]}})
        except BaseException:
            shutil.rmtree(work / "package", ignore_errors=True)
            shutil.rmtree(work / "eva", ignore_errors=True)
            (work / "package.zip").unlink(missing_ok=True)
            raise
        work.rename(destination)
        return VariantReferenceImportResult.model_validate(result)
