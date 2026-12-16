"""Prepare immutable, checked SnpEff reference bundles. Rails owns the registry."""
from __future__ import annotations

import json
import logging
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import unquote

import pysam

from config import settings
from variants.eukaryote_io import (bundle_root, bundle_roots, copy_text, file_lock, java, prune_import_inputs,
                                   read_json, run_tool, safe_path, sha256, text_input, tool_versions, write_json)

log = logging.getLogger(__name__)


def sequence_aliases(report, lengths):
    """Resolve names only inside this assembly; ambiguity is never guessed."""
    candidates = {name: {name} for name in lengths}
    reported = set()
    with text_input(report) as stream:
        for line in stream:
            if not line.strip():
                continue
            item = json.loads(line)
            names = [item.get(key) for key in ("refseqAccession", "genbankAccession", "sequenceName",
                                              "chrName", "ucscStyleName", "assignedMolecule")]
            names = [str(name) for name in names if name]
            exact = set(names) & set(lengths)
            if len(exact) != 1:
                raise ValueError("Sequence report must resolve each sequence to exactly one FASTA record")
            target = exact.pop()
            reported.add(target)
            if int(item.get("length", 0)) != lengths[target]:
                raise ValueError(f"Sequence report length disagrees with FASTA: {target}")
            for name in names:
                candidates.setdefault(name, set()).add(target)
    if reported != set(lengths):
        raise ValueError("Sequence report does not cover every FASTA contig")
    return {name: next(iter(targets)) for name, targets in candidates.items() if len(targets) == 1}


def sequence_accessions(report, aliases):
    """Each sequence's own GenBank and RefSeq accession.version and its FASTA record:
    the names that identify one exact sequence, unlike `1` or `MT`. `aliases` is
    sequence_aliases' answer for the same report."""
    found = {}
    with text_input(report) as stream:
        for line in stream:
            if line.strip():
                item = json.loads(line)
                for key in ("genbankAccession", "refseqAccession"):
                    accession = str(item.get(key) or "")
                    if accession in aliases:
                        found[accession] = aliases[accession]
    return found


# SnpEff's own GFF3 transcript types (GffType.parse). Rows of any other type are ignored,
# which orphans the exons of RNA classes such as telomerase_RNA or antisense_RNA.
SNPEFF_TRANSCRIPT_TYPES = {"mRNA", "transcript", "tRNA", "snoRNA", "rRNA", "ncRNA", "miRNA", "snRNA",
                           "pseudogenic_transcript"}


def gff3_attributes(column):
    return dict(part.split("=", 1) for part in column.split(";") if "=" in part)


# SnpEff copies gene and transcript IDs into ANN, whose fields are `|`-separated
# inside a `,`-separated, `;`-delimited INFO value, so an ID carrying any of those
# comes back unparseable: TAIR10.1 names 4,500 transcripts `rna-gnl|JCVI|mRNA.AT…`
# and every ANN they appear in has 18 fields instead of 16.
UNSAFE_IN_ANN = re.compile(r"[|,;=&\s]")


def ann_safe(identifier):
    return UNSAFE_IN_ANN.sub("_", identifier)


def gff3_structure(source):
    """Assign gene and transcript roles by parentage, not by type name.

    SnpEff registers an NCBI mRNA under its `transcript_id` attribute but links exons
    through `Parent`, reads gene-level `pseudogene` rows as transcripts of a gene named
    'null', and infers coding status from the type column, where tRNA counts as protein
    coding. Each of those fabricates genes or coding transcripts the protein check can
    never cover. The normalized file therefore states the structure: every transcript
    carries a `transcript_biotype`, a gene that parents exons or CDS directly gets a
    synthetic transcript, and a nested transcript is re-parented to its gene. Coding
    transcripts are those with CDS that plain translation reproduces; pseudogene models
    (flagged on the gene, the transcript, or only on the CDS, as T. brucei's parentless
    retrotransposon mRNAs are) and CDS with a declared translation exception (ribosomal
    slippage, transl_except) are non-coding for annotation and are reported rather than
    checked.

    A gene SnpEff cannot hold at all is removed whole and reported the same way: a
    trans-spliced organelle gene (`exception=trans-splicing`; plastid rps12, plant
    mitochondrial nad1/nad2/nad5) is one `gene` row per part on both strands with a
    transcript whose span wraps the circular contig, and NCBI writes any other
    multipart gene as repeated `gene` rows too. A gene across the origin of a circular
    contig is written past the contig's end instead (Bombyx mori's COX3, 15095..15883
    on a 15,643 bp mitochondrion). Left in, the duplicate IDs and the wrapped or
    overrunning spans crash the build instead of describing the gene.
    """
    parents, kinds, children, pseudo, exceptions = {}, {}, defaultdict(set), set(), {}
    gene_rows, unrepresentable = Counter(), {}  # feature -> why SnpEff cannot take its gene
    circular = {}  # contig -> length, from its `region` row, which NCBI writes first
    with text_input(source) as stream:
        for line in stream:
            if line.startswith("##FASTA"):
                break
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) != 9:
                continue  # normalize_annotation reports malformed rows with their line number
            attrs = gff3_attributes(fields[8])
            identifier = attrs.get("ID")
            parent_ids = [p for p in attrs.get("Parent", "").split(",") if p]
            if identifier:
                kinds[identifier], parents[identifier] = fields[2], parent_ids
                if ("pseudogen" in fields[2] or attrs.get("pseudo") == "true"
                        or "pseudogene" in attrs.get("gene_biotype", "") + attrs.get("biotype", "")):
                    pseudo.add(identifier)
                if not parent_ids:
                    gene_rows[identifier] += 1
                    if gene_rows[identifier] > 1:
                        unrepresentable.setdefault(identifier, "multipart gene")
                if "trans-splicing" in unquote(attrs.get("exception", "")):
                    unrepresentable[identifier] = "exception=trans-splicing"
                elif parent_ids and fields[2] not in ("exon", "CDS") and fields[3].lstrip("-").isdigit() \
                        and fields[4].lstrip("-").isdigit() and int(fields[3]) > int(fields[4]):
                    unrepresentable.setdefault(identifier, "transcript span wraps the contig")
                elif fields[0] in circular and fields[4].isdigit() and int(fields[4]) > circular[fields[0]]:
                    unrepresentable.setdefault(identifier, "spans the origin of a circular contig")
            if fields[2] == "region" and attrs.get("Is_circular") == "true" and fields[4].isdigit():
                circular[fields[0]] = int(fields[4])
            if fields[2] == "CDS" and attrs.get("pseudo") == "true":
                pseudo.update(parent_ids)
            for parent in parent_ids:
                children[parent].add(fields[2])
                if fields[2] == "CDS" and ("exception" in attrs or "transl_except" in attrs):
                    exceptions[parent] = ("exception=" + unquote(attrs["exception"]) if "exception" in attrs
                                          else "transl_except")

    def gene_of(identifier):
        seen = set()
        while parents.get(identifier) and identifier not in seen:
            seen.add(identifier)
            identifier = parents[identifier][0]
        return identifier

    removed = {}  # gene -> reason, and every transcript under it
    for identifier, reason in unrepresentable.items():
        removed.setdefault(gene_of(identifier), reason)
    for identifier in kinds:
        if parents[identifier] and gene_of(identifier) in removed:
            removed[identifier] = removed[gene_of(identifier)]

    genes, transcripts, synthetic = set(), {}, {}  # transcript -> (gene, row whose children define it)
    for identifier, kind in kinds.items():
        if identifier in removed:
            continue
        structured = bool(children[identifier] & {"exon", "CDS"})
        if not parents[identifier]:
            if children[identifier] or kind in ("gene", "pseudogene"):
                genes.add(identifier)
            if structured:
                synthetic[identifier] = model = f"{identifier}-transcript"
                if model in kinds:
                    raise ValueError(f"Annotation already uses the synthetic transcript ID {model}")
                transcripts[model] = (identifier, identifier)
        elif structured or kind in SNPEFF_TRANSCRIPT_TYPES:
            transcripts[identifier] = (gene_of(identifier), identifier)

    biotypes, excluded = {}, {}
    for transcript, (gene, subject) in transcripts.items():
        if subject in pseudo or gene in pseudo:
            biotypes[transcript] = "pseudogene"
        elif "CDS" in children[subject]:
            biotypes[transcript] = "non_coding" if subject in exceptions else "protein_coding"
        else:
            biotypes[transcript] = "non_coding"
        if "CDS" in children[subject] and biotypes[transcript] != "protein_coding":
            excluded[transcript] = (gene, "pseudogene" if biotypes[transcript] == "pseudogene" else exceptions[subject])
    for identifier, reason in removed.items():
        if parents[identifier] and kinds[identifier] not in ("exon", "CDS"):
            excluded[identifier] = (gene_of(identifier), reason)
    return {"genes": genes, "transcripts": transcripts, "synthetic": synthetic, "biotypes": biotypes,
            "excluded": excluded, "removed": removed}


def normalize_annotation(source, target, aliases, lengths, fmt):
    proteins = {} if fmt == "gff3" else None
    coding = 0
    structure = gff3_structure(source) if fmt == "gff3" else None
    if structure:
        renamed = {}
        for identifier in list(structure["genes"]) + list(structure["transcripts"]):
            safe = ann_safe(identifier)
            if renamed.setdefault(safe, identifier) != identifier:
                raise ValueError(f"Annotation IDs collide once made safe for ANN: {identifier} and {renamed[safe]}")
    with text_input(source) as src, open(target, "w") as out:
        for number, line in enumerate(src, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                # Sequence directives contain old aliases, and SnpEff obtains lengths from FASTA.
                if not line.startswith("##sequence-region"):
                    out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"Annotation line {number} does not have nine columns")
            if structure and structure["removed"]:
                attrs = gff3_attributes(fields[8])
                if attrs.get("ID") in structure["removed"] or any(
                        p in structure["removed"] for p in attrs.get("Parent", "").split(",")):
                    continue  # a gene SnpEff cannot hold; listed in excluded_transcripts.tsv
            canonical = aliases.get(fields[0])
            if canonical is None:
                raise ValueError(f"Unknown annotation contig at line {number}: {fields[0]}")
            if not 1 <= int(fields[3]) <= int(fields[4]) <= lengths[canonical]:
                raise ValueError(f"Unsupported/out-of-bounds annotation coordinates at line {number}")
            fields[0] = canonical
            if fmt == "gff3":
                attrs = gff3_attributes(fields[8])
                identifier = attrs.get("ID")
                parent_ids = [p for p in attrs.get("Parent", "").split(",") if p]
                parts = [p for p in fields[8].split(";")
                         if p and not p.startswith(("ID=", "Parent=", "transcript_id=", "transcript_biotype="))]
                if identifier:
                    parts.insert(0, f"ID={ann_safe(identifier)}")
                model = None
                if identifier in structure["genes"]:
                    fields[2] = "gene"
                    model = structure["synthetic"].get(identifier)
                elif identifier in structure["transcripts"]:
                    if fields[2] not in SNPEFF_TRANSCRIPT_TYPES:
                        fields[2] = "transcript"
                    parent_ids = [structure["transcripts"][identifier][0]]
                    parts.append(f"transcript_biotype={structure['biotypes'][identifier]}")
                elif fields[2] in ("exon", "CDS"):
                    parent_ids = [structure["synthetic"].get(p, p) for p in parent_ids]
                    if fields[2] == "CDS":
                        coding += 1
                        protein = unquote(attrs.get("protein_id", ""))
                        for parent in parent_ids:
                            if protein and structure["biotypes"].get(parent) == "protein_coding":
                                proteins.setdefault(protein, set()).add(ann_safe(unquote(parent)))
                if parent_ids:
                    parts.append("Parent=" + ",".join(ann_safe(p) for p in parent_ids))
                fields[8] = ";".join(parts)
                out.write("\t".join(fields) + "\n")
                if model:
                    biotype = structure["biotypes"][model]
                    out.write("\t".join([fields[0], fields[1], "mRNA" if biotype == "protein_coding" else "transcript",
                                         fields[3], fields[4], ".", fields[6], ".",
                                         f"ID={ann_safe(model)};Parent={ann_safe(identifier)};transcript_biotype={biotype}"]) + "\n")
                continue
            if fields[2] == "CDS":
                coding += 1
            out.write("\t".join(fields) + "\n")
    if coding == 0:
        raise ValueError("Annotation has no CDS features; a consequence reference needs coding models")
    return proteins, coding, structure


def protein_checks(source, target, mapping):
    """NCBI protein FASTA uses protein accessions; SnpEff checks transcript IDs.

    GTF (mapping None) keys proteins by transcript ID already. For GFF3 a protein with no
    coding transcript is left out: SnpEff would still find it through `protein_id` and
    pass its empty non-coding translation as a match.
    """
    count = 0
    with pysam.FastxFile(str(source)) as src, open(target, "w") as out:
        for entry in src:
            identifiers = {entry.name} if mapping is None else mapping.get(entry.name, ())
            for identifier in sorted(identifiers):
                out.write(f">{identifier}\n{entry.sequence}\n")
                count += 1
    if not count:
        raise ValueError("Protein validation input is empty")
    return count


def protein_check(work, db_id, proteins):
    """Compare SnpEff's translations with the independent proteins, naming failures.

    The build-time check only reports counts; the standalone command in debug mode names
    every transcript. Its OK entries repeat each protein sequence, so the retained stdout
    keeps the failures and the summary only.
    """
    run_tool(java("snpeff") + ["protein", "-d", "-noLog", "-noDownload", "-c", work / "snpeff.config",
                               "-dataDir", work / "data", db_id, proteins], work, "snpeff_protein")
    stdout = work / "snpeff_protein.stdout"
    lines = stdout.read_text().splitlines()
    stdout.write_text("".join(line + "\n" for line in lines if not line.startswith("FASTA_PROTEIN_OK")))
    summary = re.search(r"Protein check:.*?OK:\s*(\d+)\s+Not found:\s*(\d+)\s+Errors:\s*(\d+)", "\n".join(lines))
    mismatched = sorted({line.split(">", 1)[1] for line in lines if line.startswith("FASTA_PROTEIN_ERROR\t>")})
    missing = sorted(set(re.findall(r"Cannot find Protein for transcript (\S+)", (work / "snpeff_protein.log").read_text())))
    if not summary or int(summary[1]) == 0 or int(summary[2]) != 0 or int(summary[3]) != 0:
        raise ValueError("Protein validation must cover every coding transcript with no mismatches"
                         f" (mismatched: {', '.join(mismatched[:5]) or 'none'}; missing: {', '.join(missing[:5]) or 'none'};"
                         " full lists in snpeff_protein.stdout and snpeff_protein.log)")
    return int(summary[1])


# Bundles this process has verified in full, keyed by manifest path and digest,
# with each file's (size, mtime, ctime, inode) at that moment. Every submission used to
# re-hash the whole bundle, 5.5 GB for mouse, before its first variant was read.
# A published bundle never changes, so once its files have hashed to the manifest
# a file whose size, times and inode are unchanged is not read again; anything
# else is hashed again. A same-size rewrite inside one timestamp tick would pass,
# which nothing that publishes a bundle does. The manifest itself is hashed on every call.
_VERIFIED: dict[tuple[str, str], dict[str, tuple[int, int, int, int]]] = {}


def _stat_key(path):
    stat_result = path.stat()
    return (stat_result.st_size, stat_result.st_mtime_ns, stat_result.st_ctime_ns, stat_result.st_ino)


def verify_bundle(path, expected_digest=None):
    resolved = Path(path).resolve()
    root = next((root for root in bundle_roots() if resolved.is_relative_to(root)), bundle_root())
    path = safe_path(path, root)
    digest = sha256(path)
    if expected_digest and expected_digest != digest:
        raise ValueError("Reference bundle manifest checksum has changed")
    manifest = read_json(path)
    known = _VERIFIED.get((str(path), digest), {})
    seen = {}
    for name, checksum in manifest["files"].items():
        file = safe_path(path.parent / name, path.parent)
        stat_key = _stat_key(file)
        if known.get(name) != stat_key and sha256(file) != checksum:
            _VERIFIED.pop((str(path), digest), None)
            raise ValueError(f"Reference bundle checksum failed: {name}")
        seen[name] = stat_key
    _VERIFIED[(str(path), digest)] = seen
    return manifest, digest


def prepare(req):
    root = bundle_root()
    root.mkdir(parents=True, exist_ok=True)
    destination = safe_path(root / f"bundle_{req.bundle_id}", root, exists=False)
    with file_lock(root / f"bundle_{req.bundle_id}.lock"):
        if (destination / "manifest.json").exists():
            manifest, digest = verify_bundle(destination / "manifest.json")
            if manifest["request"] != req.model_dump(mode="json"):
                raise ValueError("Bundle ID already contains a different reference")
            prune_import_inputs(req.bundle_id)
            return {"success": True, "manifest_path": str(destination / "manifest.json"),
                    "digest": digest, "metadata": manifest["metadata"]}
        work = Path(tempfile.mkdtemp(prefix=f".bundle_{req.bundle_id}_", dir=root))
        try:
            spec = req.preparation
            if spec.taxonomy_id == 9606:
                raise ValueError("Human references belong to the human VCF pipeline")
            versions = tool_versions(work)
            db_id = f"euklid_{req.bundle_id}"
            db_dir = work / "data" / db_id
            db_dir.mkdir(parents=True)
            fasta = work / "reference.fa"
            copy_text(spec.fasta, fasta)
            pysam.faidx(str(fasta))
            with pysam.FastaFile(str(fasta)) as ref:
                lengths = dict(zip(ref.references, ref.lengths))
            if not lengths or any(not re.fullmatch(r"[A-Za-z0-9_.-]+", name) for name in lengths):
                raise ValueError("FASTA must contain contigs with simple, unique sequence identifiers")
            aliases = sequence_aliases(safe_path(spec.sequence_report), lengths)
            annotation = db_dir / ("genes.gff" if spec.annotation_format == "gff3" else "genes.gtf")
            copy_text(spec.annotation, work / "original_annotation.txt")
            mapping, coding, structure = normalize_annotation(work / "original_annotation.txt", annotation,
                                                               aliases, lengths, spec.annotation_format)
            excluded = structure["excluded"] if structure else {}
            if excluded:
                (work / "excluded_transcripts.tsv").write_text("transcript\tgene\treason\n" + "".join(
                    f"{transcript}\t{gene}\t{reason}\n" for transcript, (gene, reason) in sorted(excluded.items())))
            copy_text(spec.proteins, work / "original_proteins.fa")
            checked = protein_checks(work / "original_proteins.fa", db_dir / "protein.fa", mapping)
            copy_text(spec.sequence_report, work / "sequence_report.jsonl")
            # Keep a single immutable sequence copy on disk while satisfying SnpEff layout.
            (db_dir / "sequences.fa").hardlink_to(fasta)
            if not settings.snpeff_config or not Path(settings.snpeff_config).is_file():
                raise ValueError("SNPEFF_CONFIG must point to the installed SnpEff configuration")
            config = Path(settings.snpeff_config).read_text()
            for name, definition in spec.custom_codon_tables.items():
                if not re.fullmatch(r"NCBI_\d+", name) or re.search(rf"^codon\.{re.escape(name)}\s*[:=]", config, re.M):
                    raise ValueError(f"Invalid or duplicate custom codon table: {name}")
                entries = re.findall(r"([ACGT]{3})/([A-Z*])\+?", definition)
                if len({codon for codon, _ in entries}) != 64:
                    raise ValueError(f"Custom codon table {name} must define all 64 codons")
                config += f"\ncodon.{name} : {definition}\n"
            codes = {name: spec.nuclear_code for name in lengths}
            for alias, code in spec.codon_tables.items():
                if alias not in aliases:
                    raise ValueError(f"Unknown genetic-code contig: {alias}")
                codes[aliases[alias]] = code
            for code in set(codes.values()):
                if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", code) or not re.search(rf"^codon\.{re.escape(code)}\s*[:=]", config, re.M):
                    raise ValueError(f"Genetic code is absent from SnpEff configuration: {code}")
            # Store a relocatable config; each command supplies the absolute data directory.
            config += f"\n{db_id}.genome : {spec.organism.replace(chr(10), ' ')}\n"
            config += "".join(f"{db_id}.{name}.codonTable : {code}\n" for name, code in codes.items())
            (work / "snpeff.config").write_text(config)
            # This bundle requires independent protein checks; CDS FASTA is not an input. The
            # check runs after the build so that failures name their transcripts.
            run_tool(java("snpeff") + ["build", f"-{spec.annotation_format}", "-noCheckCds", "-noCheckProtein", "-noLog", "-v",
                     "-c", work / "snpeff.config", "-dataDir", work / "data", db_id], work, "snpeff_build")
            if not (db_dir / "snpEffectPredictor.bin").is_file():
                raise ValueError("SnpEff did not produce a database")
            checked_transcripts = protein_check(work, db_id, db_dir / "protein.fa")
            sources = []
            if len({source.name for source in spec.sources}) != len(spec.sources):
                raise ValueError("Annotation source names must be unique")
            for source in spec.sources:
                if source.assembly_accession != req.assembly_accession:
                    raise ValueError(f"Annotation source assembly mismatch: {source.name}")
                if any(not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", field) for field in source.fields):
                    raise ValueError("Invalid annotation field name")
                # Validate/rename via the same parser used for submissions.
                from pipelines.eukaryote_vcf import canonicalize_vcf, normalize_vcf
                raw = work / f"source_{source.name}.vcf"
                canonicalize_vcf(safe_path(source.path), raw, aliases, lengths, req.assembly_accession)
                with pysam.VariantFile(str(raw)) as catalog_vcf:
                    if set(source.fields) - set(catalog_vcf.header.info):
                        raise ValueError(f"Annotation source is missing requested fields: {source.name}")
                output = work / f"source_{source.name}.vcf.gz"
                normalized = work / f"source_{source.name}.norm.vcf.gz"
                normalize_vcf(raw, fasta, normalized, work, f"source_{source.name}")
                # The canonical copy is plain text and not read again: 17 GB for
                # cattle's EVA catalogue, beside a 1.8 GB compressed result.
                raw.unlink()
                # A catalogue can hold one allele in several representations (EVA's
                # indels do); left-aligned they collide, and the first is kept.
                run_tool(["bcftools", "norm", "-d", "exact", "-Oz", "-o", output, normalized], work,
                         f"source_{source.name}_dedupe")
                normalized.unlink()
                Path(f"{normalized}.csi").unlink(missing_ok=True)
                # SnpSift's Java tabix reader requires TBI for compressed catalogs.
                run_tool(["bcftools", "index", "-t", output], work, f"source_{source.name}_tbi")
                sources.append({"name": source.name, "path": output.name, "version": source.version,
                                "fields": source.fields, "description": source.description})
            validation = {"protein_sequences": checked, "checked_transcripts": checked_transcripts, "cds_features": coding,
                          "protein_check": "passed", "genetic_codes": codes,
                          "transcript_biotypes": dict(Counter(structure["biotypes"].values())) if structure else {},
                          "excluded_coding_transcripts": {"count": len(excluded),
                                                          "reasons": dict(Counter(reason for _, reason in excluded.values()))}}
            metadata = {"organism": spec.organism, "taxonomy_id": spec.taxonomy_id,
                        "annotation_provider": spec.annotation_provider, "contig_count": len(lengths),
                        "sources": [{k: v for k, v in s.items() if k != "path"} for s in sources],
                        "validation": validation}
            manifest = {"schema_version": 1, "request": req.model_dump(mode="json"),
                        "assembly_accession": req.assembly_accession, "annotation_release": req.annotation_release,
                        "database": db_id, "aliases": aliases, "contigs": lengths, "sources": sources,
                        "tool_versions": versions, "metadata": metadata,
                        "files": {str(p.relative_to(work)): sha256(p) for p in work.rglob("*") if p.is_file()}}
            write_json(work / "manifest.json", manifest)
            work.rename(destination)
            prune_import_inputs(req.bundle_id)
            return {"success": True, "manifest_path": str(destination / "manifest.json"),
                    "digest": sha256(destination / "manifest.json"), "metadata": metadata}
        except Exception:
            # Keep logs from failed builds for operators; never publish them as ready.
            log.exception("Variant reference build failed in %s", work)
            raise
