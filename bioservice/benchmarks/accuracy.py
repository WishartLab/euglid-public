"""Offline V1/V2 measurements against checksum-pinned assemblies and annotations.

From bioservice/: python benchmarks/accuracy.py --manifest corpus.json --out ../data/benchmarks/run
See docs/FASTA_PIPELINE.md for the manifest contract and scoring limitations.
No Rails callbacks or database access. Raw data and intermediate files stay outside git.
"""
from __future__ import annotations

import argparse
from collections import defaultdict, deque
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import time
import traceback

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from Bio import Align, SeqIO
from Bio.Seq import Seq
from services.GFF3GeneStructures import (GENE_TYPES, ParseStats, iter_gene_structures, parse_attributes,
                                         parse_multi_attribute)
from services.run_receipt import sha256_file
from tools.fasta import open_fasta_text
from tools.minimap2 import run_minimap2, parse_paf_file, minimap2_version
from tools.minimap2_windows import OVERLAP_BP, WINDOW_BP, run_minimap2_windowed
from tools.sourmash import run_sourmash_sketch, run_sourmash_search_many
from services.assembly_report import alignment_metrics

RANKS = ("assembly", "species", "genus", "family")
# What a ladder rung may leave out of the query's lineage to reach its reference.
LADDER_LEVELS = ("assembly", "species", "genus", "family", "order", "class", "phylum", "kingdom")
LADDER_METHODS = ("EUGLID", "liftoff", "lifton", "synteny", "blast_style")
# What every ladder run states about itself; ladder_report.py states it once
# for the combined report.
LADDER_LIMITATIONS = (
    "EUGLID transfers coding segments but not untranslated exons, so exon accuracy is not applicable to its output.",
    "Divergence is plotted as amino-acid identity of reciprocal best hits (DIAMOND), which stays informative where "
    "whole-genome DNA identity no longer can.",
    "EUGLID's completeness and contamination stages were not run; they do not affect transfer, and EUGLID's times "
    "exclude them.",
)
METHODS = {
    "reference_selection": "Tie-aware top-1/top-5 versus minimap2 asm20 aligned fraction × gap-inclusive identity; query assembly/species/genus/family excluded in turn.",
    "annotation_transfer": "Maximum-cardinality one-to-one same-strand gene-span matches at intersection/union ≥0.5 against the query's own annotation. Exact representative exon/CDS boundaries scored separately.",
    "protein_identity": "Global protein alignment, identical residues / alignment columns including gaps, among matched coding loci with usable models; denominator reported.",
    "frame_agreement": "Binary intact/disrupted agreement against complete, standard-code annotated CDS: the truth CDS must start with a start codon and end with a stop codon, read from the sequence. Uncertain sequence excluded. This is not validation of disruption calls on engineered mutations.",
}


def load_manifest(path):
    manifest = json.loads(path.read_text())
    if manifest.get("schema_version") != 1 or manifest.get("kind") not in ("pilot", "held_out", "ladder"):
        raise ValueError("Manifest requires schema_version=1 and kind=pilot, held_out or ladder")
    assemblies = manifest["assemblies"]
    if len({a["accession"] for a in assemblies}) != len(assemblies):
        raise ValueError("Duplicate assembly accession")
    if manifest["kind"] == "held_out":
        built = set(manifest.get("built_accessions") or [])
        if not built:
            raise ValueError("A held-out study requires the pinned built_accessions catalogue")
        for assembly in assemblies:
            own = {assembly["accession"], assembly.get("paired_accession")}
            if assembly["role"] == "both" or assembly["role"] == "query" and own & built:
                raise ValueError("Held-out query or its paired assembly is in the built catalogue")
            if assembly["role"] == "reference" and not own & built:
                raise ValueError("Held-out references must belong to the built catalogue")
    if manifest["kind"] == "ladder":
        validate_ladder(manifest)
    for assembly in assemblies:
        if not re.fullmatch(r"GC[AF]_\d+\.\d+", assembly["accession"]):
            raise ValueError("Pin each assembly accession including its version")
        if assembly.get("role") not in ("reference", "query", "both"):
            raise ValueError("Assembly role must be reference, query or both")
        if not assembly.get("source_url") or not assembly.get("annotation_release"):
            raise ValueError("Record source_url and annotation_release (use 'none' for unannotated inputs)")
        if any(not (assembly.get("taxonomy") or {}).get(rank) for rank in RANKS[1:]):
            raise ValueError("Species, genus and family identifiers are required for exclusion")
        if "fasta" not in assembly.get("files", {}):
            raise ValueError("Assembly FASTA is required")
        for descriptor in assembly["files"].values():
            file = (path.parent / descriptor["path"]).resolve()
            if sha256_file(file) != descriptor["sha256"]:
                raise ValueError(f"Input checksum differs: {file}")
            descriptor["resolved"] = str(file)
    return manifest


def validate_ladder(manifest):
    """A ladder pairs each query with references that leave out a stated part of
    its lineage (``left_out``): its assembly only, or its species, genus, family,
    order, class, phylum or kingdom. Each pair must do what it says, so a curve
    plotted by rung means what its labels claim."""
    by_accession = {a["accession"]: a for a in manifest["assemblies"]}
    if not manifest.get("pairs"):
        raise ValueError("A ladder manifest lists its query/reference pairs")
    for pair in manifest["pairs"]:
        query, reference = by_accession.get(pair["query"]), by_accession.get(pair["reference"])
        if not query or not reference:
            raise ValueError(f"Ladder pair {pair['query']}/{pair['reference']} names an assembly the manifest lacks")
        if query["role"] not in ("query", "both") or reference["role"] not in ("reference", "both"):
            raise ValueError(f"Ladder pair {pair['query']}/{pair['reference']} has the wrong roles")
        level = pair.get("left_out")
        if level not in LADDER_LEVELS:
            raise ValueError(f"Ladder pair {pair['query']}/{pair['reference']}: left_out must be one of {LADDER_LEVELS}")
        own = {query["accession"], query.get("paired_accession")} - {None}
        if reference["accession"] in own or reference.get("paired_accession") in own:
            raise ValueError(f"Ladder pair {pair['query']}/{pair['reference']} pairs an assembly with itself")
        if level != "assembly":
            mine, theirs = query["taxonomy"].get(level), reference["taxonomy"].get(level)
            if not mine or mine == theirs:
                raise ValueError(f"Ladder pair {pair['query']}/{pair['reference']} does not leave out the query's {level}")


def eligible(query, references, exclusion):
    # GCA/GCF paired accessions may identify the same underlying assembly.
    own = {query["accession"], query.get("paired_accession")}
    result = []
    for reference in references:
        if reference["accession"] in own or reference.get("paired_accession") == query["accession"]:
            continue
        if exclusion != "assembly" and reference["taxonomy"][exclusion] == query["taxonomy"][exclusion]:
            continue
        result.append(reference)
    return result


def top_hits(scores, truth, k):
    """Include ties at the cutoff; no arbitrary accession tie-break earns a hit."""
    if not scores or max(scores.values()) <= 0 or not truth or max(truth.values()) <= 0:
        return None
    best = max(truth.values())
    correct = {key for key, value in truth.items() if abs(value - best) <= 1e-9}
    cutoff = sorted(scores.values(), reverse=True)[min(k, len(scores)) - 1]
    return int(any(scores.get(key, float("-inf")) >= cutoff for key in correct))


def annotation(path, problems=None, export=False):
    """An annotation's gene loci with their representative transcript. Malformed
    lines, or exons and CDS rows without a transcript, make a truth annotation
    unscorable, so they raise. Given a ``problems`` list (a reference
    annotation, whose rows only limit what can be transferred), they are
    described there instead.

    With ``export``, loci are what Rails exports to a comparison
    (SubmissionReference): the representative transcript's span, which holds
    every piece of a trans-spliced organellar gene where the gene row may not,
    and no CDS for a pseudogene's transcript."""
    loci, transcripts = {}, {}
    stats = ParseStats()
    def locus(record):
        loci[record["gene_gff_id"]] = {
            "id": record["gene_gff_id"], "contig": record["chromosome_accession"],
            "start": record["start"], "stop": record["stop"],
            "strand": -1 if record["orientation"] == "minus" else 1,
            "name": record["symbol"] or record["locus_tag"] or record["gene_gff_id"],
            "gene_id": record["ncbi_gene_id"], "type": record["biotype_family"],
            "protein_accession": record["protein_accession"],
        }
    for tx, _ in iter_gene_structures(str(path), stats=stats, gene_cb=locus):
        if tx["is_representative"]:
            transcripts[tx["gene_gff_id"]] = tx
    if stats.malformed_lines or stats.orphan_parts or stats.orphan_transcripts:
        if problems is None:
            raise ValueError(f"Annotation cannot be scored reliably: {stats}")
        problems.append(f"{Path(path).name}: {stats.malformed_lines} malformed lines, {stats.orphan_parts} exon/CDS rows "
                        f"and {stats.orphan_transcripts} transcripts without a parent were left out")
    for key, tx in transcripts.items():
        loci[key].update(exons=tx["exons"], cds=tx["cds"] or None, partial=tx["partial"],
                         phases=tx["cds_phases"], transl_table=tx["transl_table"] or 1)
        if export:
            loci[key].update(contig=tx["chromosome_accession"], start=tx["start"], stop=tx["stop"],
                             strand=-1 if tx["orientation"] == "minus" else 1,
                             cds=None if tx["pseudo"] else tx["cds"] or None)
    return list(loci.values())


ORGANELLE_GENOMES = {"mitochondrion": "Mitochondrion", "chloroplast": "Chloroplast", "plastid": "Plastid",
                     "apicoplast": "Apicoplast", "kinetoplast": "Kinetoplast"}


def reference_contigs(gff):
    """The reference's sequences with their NCBI molecule type, read from the
    GFF3's region rows (``genome=mitochondrion`` and so on). Rails passes the
    same from the sequence report to a comparison, which treats organelle
    genomes as circular."""
    contigs = {}
    with open(gff) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) < 9 or fields[2] != "region" or fields[0] in contigs:
                continue
            attributes = dict(kv.split("=", 1) for kv in fields[8].split(";") if "=" in kv)
            contigs[fields[0]] = ORGANELLE_GENOMES.get(attributes.get("genome", "").lower(), "Chromosome")
    return [{"accession": accession, "molecule_type": kind} for accession, kind in contigs.items()]


def match_loci(predicted, truth, threshold=0.5):
    """Maximum cardinality matching prevents duplicate predictions earning recall."""
    bins, edges = defaultdict(set), {}
    for j, gene in enumerate(truth):
        for block in range(gene["start"] // 50000, gene["stop"] // 50000 + 1):
            bins[gene["contig"], gene["strand"], block].add(j)
    for i, gene in enumerate(predicted):
        possible = set()
        for block in range(gene["start"] // 50000, gene["stop"] // 50000 + 1):
            possible.update(bins[gene["contig"], gene["strand"], block])
        candidates = []
        for j in possible:
            other = truth[j]
            overlap = max(0, min(gene["stop"], other["stop"]) - max(gene["start"], other["start"]) + 1)
            union = gene["stop"] - gene["start"] + other["stop"] - other["start"] + 2 - overlap
            if overlap / union >= threshold:
                candidates.append((overlap / union, j))
        edges[i] = [j for _, j in sorted(candidates, reverse=True)]
    owner, assigned = {}, {}
    for root in range(len(predicted)):
        queue, visited, parent = deque([root]), {root}, {}
        free = None
        while queue and free is None:
            i = queue.popleft()
            for j in edges[i]:
                if j in parent:
                    continue
                parent[j] = i
                if j not in owner:
                    free = j
                    break
                if owner[j] not in visited:
                    visited.add(owner[j])
                    queue.append(owner[j])
        while free is not None:
            i = parent[free]
            previous = assigned.get(i)
            owner[free] = i
            assigned[i] = free
            free = previous
    return sorted((i, j) for j, i in owner.items())


def boundary_metrics(predicted, truth, field):
    def boundaries(genes):
        return {(g["contig"], g["strand"], start, stop) for g in genes for start, stop in (g.get(field) or [])}
    expected, actual = boundaries(truth), boundaries(predicted)
    correct = len(actual & expected)
    return {f"{field}_precision": correct / len(actual) if actual else None,
            f"{field}_recall": correct / len(expected) if expected else None,
            f"{field}_predicted": len(actual), f"{field}_truth": len(expected)}


def coding_sequence(gene, sequences):
    dna = "".join(sequences[gene["contig"]][lo - 1:hi] for lo, hi in sorted(gene["cds"]))
    return str(Seq(dna).reverse_complement()) if gene["strand"] == -1 else dna


def intact(dna):
    return len(dna) % 3 == 0 and dna.startswith("ATG") and dna[-3:] in ("TAA", "TAG", "TGA") and "*" not in str(Seq(dna).translate())[:-1]


def complete_model(dna):
    """A coding model with a start codon at its 5' end and a stop codon at its 3'
    end, read from the sequence. NCBI's transcript ``partial`` flag cannot say
    this: it also marks UTR-less mRNAs (every yeast mRNA) whose CDS is complete,
    and transfer tools copy it from the reference."""
    return dna[:3] == "ATG" and dna[-3:] in ("TAA", "TAG", "TGA")


def score_annotation(predicted, truth, sequences, proteins, *, has_exons=True, spans_are_coding=False):
    """``spans_are_coding``: every prediction is a coding locus given as a span
    alone (a protein's hits), so all count toward coding recall and precision
    and the CDS boundary scores do not apply."""
    pairs = match_loci(predicted, truth)
    output = {"predicted_genes": len(predicted), "truth_genes": len(truth), "matched_genes": len(pairs),
              "gene_precision": len(pairs) / len(predicted) if predicted else None,
              "gene_recall": len(pairs) / len(truth) if truth else None,
              **boundary_metrics(predicted, truth, "cds"), **boundary_metrics(predicted, truth, "exons")}
    coding_predicted = predicted if spans_are_coding else [g for g in predicted if g.get("cds")]
    coding_truth = [g for g in truth if g.get("cds")]
    coding_matches = len(match_loci(coding_predicted, coding_truth))
    output.update(coding_predicted=len(coding_predicted), coding_truth=len(coding_truth), coding_matched=coding_matches,
                  coding_precision=coding_matches / len(coding_predicted) if coding_predicted else None,
                  coding_recall=coding_matches / len(coding_truth) if coding_truth else None)
    if not has_exons:
        output.update(exons_precision=None, exons_recall=None)
    if spans_are_coding:
        output.update(cds_precision=None, cds_recall=None)
    identities, agreements = [], []
    aligner = Align.PairwiseAligner(mode="global", match_score=2, mismatch_score=-1, open_gap_score=-5, extend_gap_score=-0.5)
    for i, j in pairs:
        p, t = predicted[i], truth[j]
        if not p.get("cds") or not t.get("cds"):
            continue
        if p.get("transl_table", 1) != 1 or t.get("transl_table", 1) != 1 or any(t.get("phases", [])[:1]):
            continue
        pdna, tdna = coding_sequence(p, sequences), coding_sequence(t, sequences)
        if set(pdna + tdna) - set("ACGT") or not complete_model(tdna):
            continue
        pframe = p.get("frame_status")
        if pframe not in ("not_assessed", "partial", "sequence_uncertain"):
            agreements.append((pframe == "intact" if pframe else intact(pdna)) == intact(tdna))
        expected = proteins.get(t.get("protein_accession"))
        translated = str(Seq(pdna[:len(pdna) - len(pdna) % 3]).translate()).rstrip("*")
        if expected and translated:
            counts = aligner.align(expected.rstrip("*"), translated)[0].counts()
            identities.append(counts.identities / (counts.identities + counts.mismatches + counts.gaps))
    output.update(protein_identity=sum(identities) / len(identities) if identities else None,
                  protein_pairs=len(identities), frame_agreement=sum(agreements) / len(agreements) if agreements else None,
                  frame_pairs=len(agreements))
    return output


def materialize(assembly, out):
    """Each input inside the run directory, where tools may index it: linked when
    it is plain text (a mammal is gigabytes), decompressed when gzipped."""
    directory = out / "inputs" / assembly["accession"]
    directory.mkdir(parents=True)
    result = {}
    for key, descriptor in assembly["files"].items():
        destination = directory / ("genome.fna" if key == "fasta" else key)
        with open(descriptor["resolved"], "rb") as probe:
            gzipped = probe.read(2) == b"\x1f\x8b"
        if gzipped:
            with open_fasta_text(descriptor["resolved"]) as source, destination.open("w") as target:
                shutil.copyfileobj(source, target)
        else:
            destination.symlink_to(descriptor["resolved"])
        result[key] = destination
    return result


def read_sequences(path):
    return {record.id: str(record.seq).upper() for record in SeqIO.parse(path, "fasta")}


def selection(query, references, files, out, threads):
    q = query["accession"]
    qseq = read_sequences(files[q]["fasta"])
    truth, comparisons = {}, {}
    for reference in eligible(query, references, "assembly"):
        r = reference["accession"]
        paf = out / f"{q}-{r}.paf"
        run_minimap2(files[r]["fasta"], files[q]["fasta"], paf, preset="asm20", threads=threads, eqx=True)
        metrics, _ = alignment_metrics(parse_paf_file(paf, strict=True), {n: len(s) for n, s in qseq.items()},
                                      {n: len(s) for n, s in read_sequences(files[r]["fasta"]).items()})
        identity = metrics["identity"]["weighted_mean"] or 0
        fraction = metrics["upload"]["aligned_fraction"]
        truth[r] = identity * fraction
        comparisons[r] = {"alignment_identity": identity, "aligned_fraction": fraction}
    rows = []
    for ksize in (31, 21):
        scratch = out / f"k{ksize}"
        scratch.mkdir(exist_ok=True)
        signatures = {}
        for accession, data in files.items():
            target = scratch / f"{accession}.fna"
            shutil.copyfile(data["fasta"], target)
            signatures[accession] = run_sourmash_sketch(target, ksize=ksize, scaled=1000)
        available = eligible(query, references, "assembly")
        start = time.monotonic()
        matches = run_sourmash_search_many(signatures[q], [signatures[r["accession"]] for r in available])
        scores = {r["accession"]: m.similarity if m else 0 for r, m in zip(available, matches)}
        for exclusion in RANKS:
            candidates = eligible(query, references, exclusion)
            scoped = {r["accession"]: scores[r["accession"]] for r in candidates}
            aligned = {key: truth[key] for key in scoped}
            rows.append({"query": q, "method": f"sourmash k={ksize}, scaled=1000", "exclusion": exclusion,
                         "candidates": len(scoped), "top1": top_hits(scoped, aligned, 1), "top5": top_hits(scoped, aligned, 5),
                         "best_containment": max(scoped.values()) if scoped else None,
                         "top_score_ties": sum(value == max(scoped.values()) for value in scoped.values()) if scoped else 0,
                         "best_truth_aligned_fraction": comparisons[max(aligned, key=aligned.get)]["aligned_fraction"] if aligned else None,
                         "search_seconds": time.monotonic() - start})
    return rows, comparisons


def read_as_genes(path, notes):
    """A truth annotation or a baseline's output as its gene loci, with a
    parentless transcript that holds exons or CDS read as a gene. RefSeq writes
    some organellar RNAs that way, with no gene row (the D. simulans
    mitochondrion's tRNAs and rRNAs), and LiftOn writes an organellar gene the
    reference models as gene then CDS as one parentless mRNA under the gene's
    own ID. A gene-model reader takes such a row for a standalone feature and
    orphans its parts. Each is counted in ``notes``; anything else without a
    parent still makes the annotation unscorable. A reference is read as
    production reads it instead (``annotation(..., export=True)``)."""
    def rows(handle):
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            yield line, (None if line.startswith("#") or len(fields) < 9 else fields)
    parents, parentless = set(), set()
    with Path(path).open() as handle:
        for _, fields in rows(handle):
            if fields is None:
                continue
            attrs = parse_attributes(fields[8])
            if fields[2] in ("exon", "CDS"):
                parents.update(parse_multi_attribute(attrs.get("Parent", "")))
            elif fields[2] not in GENE_TYPES and not attrs.get("Parent") and attrs.get("ID"):
                parentless.add(attrs["ID"])
    promoted = parentless & parents
    if not promoted:
        return annotation(path)
    read_as = Path(path).with_name(f"{Path(path).stem}.as-genes.gff3")
    with Path(path).open() as source, read_as.open("w") as target:
        for line, fields in rows(source):
            if fields is not None and fields[2] not in GENE_TYPES and parse_attributes(fields[8]).get("ID") in promoted \
                    and not parse_attributes(fields[8]).get("Parent"):
                line = "\t".join([*fields[:2], "gene", *fields[3:]]) + "\n"
            target.write(line)
    notes.append(f"{len(promoted)} parentless transcript rows holding exons or CDS (organellar genes written without "
                 "a gene row) were read as the genes they name.")
    return annotation(read_as)


# EUGLID's designed refusal when the upload and reference share no alignable
# DNA (pipelines/comparative.py): the uploader gets a failed job and no genes.
EUGLID_REFUSAL = "No assembly alignments found"


@contextmanager
def heavy_step():
    """With BENCHMARK_HEAVY_LOCK naming a file, hold its lock through a
    memory-heavy step (whole-genome minimap2, EUGLID's comparison, translated
    MMseqs2), so ladders run in parallel take turns at their memory peaks.
    Timing starts once the lock is held."""
    path = os.environ.get("BENCHMARK_HEAVY_LOCK")
    if not path:
        yield
        return
    import fcntl
    with open(path, "a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(handle, fcntl.LOCK_UN)


def failure(exc):
    """A method's failure as a transfer row states it: the exception, and for a
    tool, the last lines it wrote."""
    reason = f"{type(exc).__name__}: {exc}"
    if isinstance(exc, subprocess.TimeoutExpired):
        reason = f"timed out after {exc.timeout:.0f} s"
    return {"status": "failed", "reason": reason[:500]}


def annotation_notes(rows):
    """What the rows' reference and truth annotations needed, each stated once."""
    problems = {(row["reference"], problem) for row in rows for problem in row.get("reference_annotation_problems") or []}
    notes = {(row["query"], note) for row in rows for note in row.get("truth_annotation_notes") or []}
    return ([f"Reference {reference} annotation: {problem}" for reference, problem in sorted(problems)]
            + [f"Truth {query} annotation: {note}" for query, note in sorted(notes)])


def unscorable(exc):
    """A method that ran but whose output could not be read or scored."""
    return {"status": "failed", "reason": f"output could not be scored: {failure(exc)['reason']}"[:500]}


def measure_pair(pair, methods, measure):
    """A ladder pair's rows from ``measure``. When the pair itself cannot be
    measured (its distance or its truth annotation fails before any method has
    a row), every method is recorded as failed with the reason, the traceback
    goes to the log, and the ladder goes on to its next pair."""
    try:
        return measure()
    except Exception as exc:
        traceback.print_exc()
        reason = f"pair could not be measured: {failure(exc)['reason']}"[:500]
        return [{"query": pair["query"], "reference": pair["reference"], "ladder": pair["ladder"],
                 "left_out": pair["left_out"], "method": method, "status": "failed", "reason": reason}
                for method in methods]


def transfer(query, reference, files, out, comparisons, threads, baselines, record_failures=False, timeout=10800):
    """EUGLID and the Liftoff/LiftOn baselines on one pair. A method that fails
    raises, unless ``record_failures``: then its row says it failed and why,
    and the other methods still run (the ladders, where one time-out must not
    discard a day of measurements)."""
    from pipelines import comparative
    q, r = query["accession"], reference["accession"]
    for accession in (q, r):
        if not all(key in files[accession] for key in ("gff", "proteins")):
            raise ValueError("Transfer pairs require FASTA, GFF3 and proteins for both assemblies")
    directory = out / f"transfer-{r}-{q}"
    directory.mkdir()
    reference_problems, truth_notes = [], []
    refgenes, truth = annotation(files[r]["gff"], reference_problems, export=True), read_as_genes(files[q]["gff"], truth_notes)
    source_proteins = read_sequences(files[r]["proteins"])
    proteins_path = directory / "reference.faa"
    with proteins_path.open("w") as handle:
        for index, gene in enumerate(refgenes, 1):
            gene["id"] = index
            protein = source_proteins.get(gene.get("protein_accession"))
            if protein:
                handle.write(f">{index}\n{protein}\n")
    genes = directory / "reference.jsonl"
    genes.write_text("".join(json.dumps(g) + "\n" for g in refgenes))
    comparative._progress = lambda *a, **kw: None
    sequences, proteins = read_sequences(files[q]["fasta"]), read_sequences(files[q]["proteins"])
    common = {"query": q, "reference": r, **comparisons[r], "reference_annotation_problems": reference_problems,
              "truth_annotation_notes": truth_notes}
    error = None
    with heavy_step():
        started = time.monotonic()
        try:
            comparative.run_submission_comparison(reference_accession=r, upload_fasta_path=str(files[q]["fasta"]),
                reference_fasta_path=str(files[r]["fasta"]), reference_genes_path=str(genes),
                reference_proteins_path=str(proteins_path) if proteins_path.stat().st_size else None,
                reference_provenance={"reference_contigs": reference_contigs(files[r]["gff"])},
                job_id=f"benchmark_{q}", out_dir=str(directory),
                force_rebuild=True, pipeline_parameters={"threads": threads})
        except Exception as exc:
            if not record_failures:
                raise
            error = exc
        elapsed = time.monotonic() - started
    if error is not None:
        if str(error).startswith(EUGLID_REFUSAL):
            # Scored as what the uploader receives: nothing.
            rows = [{**common, "method": "EUGLID", "status": "refused", "reason": str(error), "seconds": elapsed,
                     **score_annotation([], truth, sequences, proteins, has_exons=False)}]
        else:
            rows = [{**common, "method": "EUGLID", "seconds": elapsed, **failure(error)}]
    else:
        try:
            payload = json.loads((directory / "genes.json").read_text())
            predicted = [{**g, "cds": g["cds"].get("segments"), "frame_status": g["cds"].get("status")}
                         for g in payload["genes"]]
            rows = [{**common, "method": "EUGLID", "status": "completed", "seconds": elapsed,
                     **score_annotation(predicted, truth, sequences, proteins, has_exons=False)}]
            # Which of EUGLID's two tracks found each gene: the nucleotide projection
            # through minimap2, the protein placement with miniprot, or both. Precision
            # and recall of each subset show where each carries the transfer.
            for track in ("nucleotide", "protein"):
                subset = [g for g in predicted if track in (g.get("evidence") or ["nucleotide"])]
                rows.append({**common, "method": f"EUGLID {track} evidence", "status": "completed", "seconds": None,
                             **score_annotation(subset, truth, sequences, proteins, has_exons=False)})
        except Exception as exc:
            if not record_failures:
                raise
            rows = [{**common, "method": "EUGLID", "seconds": elapsed, **unscorable(exc)}]
    # ``baselines`` is True for both, or the set of baselines to run.
    enabled = set(baselines) if isinstance(baselines, (set, frozenset, list, tuple)) else \
        ({"liftoff", "lifton"} if baselines else set())
    for method in ("liftoff", "lifton"):
        if method not in enabled or not shutil.which(method):
            rows.append({**common, "method": method, "status": "unavailable", "reason": "not enabled or executable absent"})
            continue
        work = directory / method
        work.mkdir()
        output = work / "mapped.gff3"
        command = [method, str(files[q]["fasta"]), str(files[r]["fasta"]), "-g", str(files[r]["gff"]), "-o", str(output),
                   "--threads" if method == "lifton" else "-p", str(threads)]
        started = time.monotonic()
        try:
            with (work / "tool.log").open("w") as log:
                subprocess.run(command, cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=timeout)
        except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
            if not record_failures:
                raise
            tail = (work / "tool.log").read_text(errors="replace").strip().splitlines()[-3:]
            row = failure(exc)
            rows.append({**common, "method": method, "seconds": time.monotonic() - started,
                         **row, "reason": (row["reason"] + (" | " + " / ".join(tail) if tail else ""))[:500]})
            continue
        seconds = time.monotonic() - started
        warnings = []
        finding = re.search(r"GFF3 input validator: (\d+) finding\(s\) \((\d+) error, (\d+) warning\)", (work / "tool.log").read_text())
        if finding:
            warnings.append(f"Input validator reported {finding[1]} findings ({finding[2]} errors, {finding[3]} warnings); the tool continued with default non-strict validation.")
        try:
            scores = score_annotation(read_as_genes(output, warnings), truth, sequences, proteins)
        except Exception as exc:
            if not record_failures:
                raise
            rows.append({**common, "method": method, "seconds": seconds, **unscorable(exc)})
            continue
        rows.append({**common, "method": method, "status": "completed", "seconds": seconds,
                     "warnings": warnings,
                     "command": [str(Path(token).relative_to(out)) if token.startswith(str(out) + "/") else token for token in command],
                     **scores})
    return rows


def ladder_pair(pair, by_accession, files, out, threads, methods, tools, keep=False, timeout=10800):
    """Every method on one query/reference pair, each row carrying the pair's
    distance: DNA identity and aligned fraction (minimap2 asm20, windowed as
    EUGLID windows) and amino-acid identity (reciprocal best DIAMOND hits)."""
    from benchmarks import transfer_methods as tm
    q, r = pair["query"], pair["reference"]
    query, reference = by_accession[q], by_accession[r]
    distance = out / f"distance-{r}-{q}"
    distance.mkdir()
    lengths = lambda path: {record.id: len(record.seq) for record in SeqIO.parse(path, "fasta")}
    query_lengths, reference_lengths = lengths(files[q]["fasta"]), lengths(files[r]["fasta"])
    paf = distance / "asm20.paf"
    with heavy_step():
        run_minimap2_windowed(target_fasta=files[r]["fasta"], query_fasta=files[q]["fasta"], output_paf=paf,
                              lengths=query_lengths, work_dir=distance / "windows", runner=run_minimap2,
                              window=WINDOW_BP, overlap=OVERLAP_BP, preset="asm20", threads=threads, eqx=True,
                              minibatch="2G")
    records = parse_paf_file(paf, strict=True)
    metrics, _ = alignment_metrics(records, query_lengths, reference_lengths)
    comparisons = {r: {"alignment_identity": metrics["identity"]["weighted_mean"] or 0,
                       "aligned_fraction": metrics["upload"]["aligned_fraction"]}}
    query_loci, reference_loci = annotation(files[q]["gff"], []), annotation(files[r]["gff"], [], export=True)
    tm.representative_proteins(query_loci, read_sequences(files[q]["proteins"]), distance / "query.faa")
    tm.representative_proteins(reference_loci, read_sequences(files[r]["proteins"]), distance / "reference.faa")
    if tools.get("diamond"):
        comparisons[r].update(tm.aai(distance / "query.faa", distance / "reference.faa", distance / "aai",
                                     threads=threads, diamond=tools["diamond"]))
    labels = {"ladder": pair["ladder"], "left_out": pair["left_out"]}

    rows = []
    if "EUGLID" in methods:
        rows = transfer(query, reference, files, out, comparisons, threads, baselines={"liftoff", "lifton"} & set(methods),
                        record_failures=True, timeout=timeout)
    directory = out / f"transfer-{r}-{q}"
    truth_notes = []
    truth = read_as_genes(files[q]["gff"], truth_notes)
    sequences, proteins = read_sequences(files[q]["fasta"]), read_sequences(files[q]["proteins"])
    common = {"query": q, "reference": r, **comparisons[r], "truth_annotation_notes": truth_notes}

    def extra(method, needs, run):
        if method not in methods:
            return
        if not all(tools.get(name) for name in needs):
            rows.append({**common, "method": method, "status": "unavailable", "reason": "executable absent"})
            return
        started = time.monotonic()
        try:
            predicted, options, details = run()
        except Exception as exc:
            stderr = getattr(exc, "stderr", None)
            row = failure(exc)
            if isinstance(stderr, bytes):
                row["reason"] = (row["reason"] + " | " + stderr.decode(errors="replace").strip()[-300:])[:500]
            rows.append({**common, "method": method, "seconds": time.monotonic() - started, **row})
            return
        seconds = time.monotonic() - started
        try:
            scores = score_annotation(predicted, truth, sequences, proteins, **options)
        except Exception as exc:
            rows.append({**common, "method": method, "seconds": seconds, **unscorable(exc)})
            return
        rows.append({**common, "method": method, "status": "completed", "seconds": seconds, **details, **scores})

    def synteny():
        work = directory / "synteny"
        work.mkdir(parents=True, exist_ok=True)
        over = tm.liftover_chains(paf, files[r]["fasta"], files[q]["fasta"], reference_lengths, query_lengths, work,
                                  tools=tools)
        genes, counts = tm.liftover_genes(files[r]["gff"], over, work, tools=tools)
        return genes, {}, {"alignment_chains": len(records), "transcripts_lifted": counts["lifted"],
                           "reference_transcripts": counts["transcripts"]}

    def blast_style():
        work = directory / "blast_style"
        with heavy_step():
            hits = tm.mmseqs_hits(distance / "reference.faa", files[q]["fasta"], work, threads=threads,
                                  mmseqs=tools["mmseqs"])
        return tm.blast_style_genes(hits), {"has_exons": False, "spans_are_coding": True}, {}

    directory.mkdir(exist_ok=True)
    extra("synteny", tm.SYNTENY_TOOLS, synteny)
    extra("blast_style", ("mmseqs",), blast_style)
    rows = [{**row, **labels} for row in rows]
    if not keep:
        prune(distance)
        prune(directory)
    return rows


# Kept when a pair's intermediates are pruned: receipts, logs and reports.
_KEEP_SUFFIXES = (".log", ".receipt.json", ".report.json", ".metadata.json", ".csv")


def prune(directory):
    """Remove a scored pair's bulky intermediates (alignments, indices, genome
    copies, tool scratch) and gzip what a reviewer may want to open again
    (annotations and tables). Receipts, logs and reports stay as they are."""
    import gzip
    for path in sorted(Path(directory).rglob("*"), key=lambda p: len(p.parts), reverse=True):
        if path.is_symlink() or (path.is_file() and path.suffix in (".paf", ".fai", ".mmi", ".dmnd", ".chain", ".fna",
                                                                     ".fa", ".faa", ".db", ".sqlite", ".npy", ".2bit")):
            path.unlink()
        elif path.is_dir():
            if path.name in ("tmp", "windows", "intermediate_files") or not any(path.iterdir()):
                shutil.rmtree(path)
        elif path.is_file() and not path.name.endswith(_KEEP_SUFFIXES) and path.suffix != ".gz" \
                and path.stat().st_size > 1_000_000:
            with path.open("rb") as source, gzip.open(f"{path}.gz", "wb") as target:
                shutil.copyfileobj(source, target)
            path.unlink()


def source_digest(root=Path(__file__).resolve().parents[1]):
    """One SHA-256 over the bioservice's Python source outside tests and
    benchmarks: the pipeline code a run measured, whether or not the copy it
    ran from is a git checkout."""
    import hashlib
    digest = hashlib.sha256()
    for path in sorted(root.rglob("*.py")):
        relative = path.relative_to(root)
        if relative.parts[0] in ("tests", "benchmarks") or "__pycache__" in relative.parts:
            continue
        digest.update(f"{relative.as_posix()}\0{sha256_file(path)}\n".encode())
    return digest.hexdigest()


def revision():
    """The commit and uncommitted diff the code came from: from git, or for a
    copy synced to another host, from the REVISION file written beside it."""
    git = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True, cwd=Path(__file__).parent)
    if git.returncode == 0:
        diff = subprocess.run(["git", "diff", "--binary", "HEAD"], capture_output=True, cwd=Path(__file__).parent)
        return git.stdout.strip(), __import__("hashlib").sha256(diff.stdout).hexdigest()
    recorded = Path(__file__).resolve().parents[1] / "REVISION"
    if recorded.is_file():
        data = json.loads(recorded.read_text())
        return data.get("git_sha", ""), data.get("working_tree_diff_sha256")
    return "", None


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def figure(path, rows):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4))
    # Ladders plot coding recall against amino-acid divergence, which spans the
    # distances where whole-genome alignment no longer does.
    by_aai = any(row.get("aai") is not None for row in rows)
    divergence = (lambda row: 1 - row["aai"]) if by_aai else (lambda row: 1 - row["alignment_identity"])
    recall = "coding_recall" if by_aai else "gene_recall"
    for method in sorted({row["method"] for row in rows if row.get(recall) is not None}):
        points = sorted((divergence(row), row[recall]) for row in rows if row["method"] == method
                        and row.get(recall) is not None and (row.get("aai") is not None or not by_aai))
        ax.plot([p[0] for p in points], [p[1] for p in points], "o", label=method)
    if ax.lines:
        ax.legend()
    else:
        ax.text(0.5, 0.5, "No annotation transfer measurements", ha="center", transform=ax.transAxes)
    ax.set(xlabel="Amino-acid divergence (1 − AAI)" if by_aai else "Divergence on aligned sequence (1 − identity)",
           ylabel="Coding-gene recall" if by_aai else "Gene-span recall", ylim=(0, 1.05))
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--baselines", action="store_true")
    parser.add_argument("--ladder", action="append", default=[],
                        help="ladder manifests: run only these ladders (by query accession); repeatable")
    parser.add_argument("--methods", default=",".join(LADDER_METHODS),
                        help="ladder manifests: comma-separated methods to run")
    parser.add_argument("--reference", action="append", default=[],
                        help="ladder manifests: run only the selected ladders' pairs with these references; repeatable, "
                             "to split one ladder across processes")
    parser.add_argument("--keep-intermediates", action="store_true",
                        help="ladder manifests: keep each pair's alignments and tool scratch")
    parser.add_argument("--tool-timeout", type=int, default=10800,
                        help="seconds a Liftoff or LiftOn run may take before it is recorded as timed out")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    os.environ["MINIMAP2_THREADS"] = os.environ["MINIPROT_THREADS"] = str(args.threads)
    manifest = load_manifest(args.manifest.resolve())
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, args.out / "harness.py")
    started = time.monotonic()
    versions = {"minimap2": minimap2_version(), "python": platform.python_version()}
    environments = {}
    from benchmarks import transfer_methods as tm
    tools = {name: tm.tool(name) for name in ("diamond", "mmseqs", *tm.SYNTENY_TOOLS)}
    for name, command in (("diamond", ["version"]), ("mmseqs", ["version"])):
        if tools[name]:
            reply = subprocess.run([tools[name], *command], capture_output=True, text=True, timeout=30)
            versions[name] = ((reply.stdout or reply.stderr).strip().splitlines() or ["unreported"])[-1][:200]
        else:
            versions[name] = None
    for name, package in (("paf2chain", "paf2chain"), ("chainToPslBasic", "ucsc-chaintopslbasic"),
                          ("faToTwoBit", "ucsc-fatotwobit"), ("axtChain", "ucsc-axtchain"),
                          ("chainMergeSort", "ucsc-chainmergesort"), ("chainNet", "ucsc-chainnet"),
                          ("netChainSubset", "ucsc-netchainsubset"), ("gff3ToGenePred", "ucsc-gff3togenepred"),
                          ("liftOver", "ucsc-liftover")):
        versions[name] = tm.conda_version(tools[name], package) or ("unreported" if tools[name] else None)
    for tool in ("sourmash", "miniprot", "liftoff", "lifton"):
        if shutil.which(tool):
            version = subprocess.run([tool, "--version"], capture_output=True, text=True, timeout=30)
            lines = (version.stdout or version.stderr).strip().splitlines()
            versions[tool] = lines[-1][:200] if version.returncode == 0 and lines else "unreported"
            if tool in ("liftoff", "lifton"):
                interpreter = Path(shutil.which(tool)).parent / "python"
                if interpreter.is_file():
                    probe = subprocess.run([str(interpreter), "-c", "import importlib.metadata as m,json; print(json.dumps({k:m.version(k) for k in ('liftoff','lifton','biopython','numpy','networkx','gffutils','pysam','pyfaidx','ujson')}))"], capture_output=True, text=True, timeout=30)
                    if probe.returncode == 0:
                        environments[tool] = json.loads(probe.stdout)
        else:
            versions[tool] = None
    git_sha, diff_sha256 = revision()
    summary = {"schema_version": 1, "measurement": "measured", "kind": manifest["kind"], "title": manifest["title"],
               "date": datetime.now(timezone.utc).isoformat(), "software_versions": versions,
               "baseline_environments": environments, "platform": platform.platform(),
               "git_sha": git_sha, "working_tree_diff_sha256": diff_sha256, "source_sha256": source_digest(),
               "harness_sha256": sha256_file(__file__),
               "code_sha256": {path.name: sha256_file(path) for path in sorted(Path(__file__).parent.glob("*.py"))},
               "manifest_sha256": sha256_file(args.manifest), "methods": METHODS,
               "parameters": {"threads": args.threads, "baselines": args.baselines, "ladders": args.ladder,
                              "methods": args.methods.split(",") if manifest["kind"] == "ladder" else None,
                              "references": args.reference, "tool_timeout": args.tool_timeout,
                              "heavy_lock": bool(os.environ.get("BENCHMARK_HEAVY_LOCK"))},
               "limitations": manifest.get("limitations", []) + (list(LADDER_LIMITATIONS) if manifest["kind"] == "ladder" else [
                   "Alignment-based truth is limited to sequence minimap2 asm20 aligns; taxa with no alignment are unscored.",
                   "EUGLID transfers coding segments but not untranslated exons, so exon accuracy is not applicable "
                   "to its output."]) + [
                   ("Pilot measurements do not" if manifest["kind"] == "pilot" else "This held-out run does not")
                   + " establish accuracy across eukaryotes or clinical validity."],
               "assemblies": [{key: value for key, value in a.items() if key != "files"} | {
                   "checksums": {k: v["sha256"] for k, v in a["files"].items()}} for a in manifest["assemblies"]],
               "selection": [], "transfer": [], "status": "running"}
    if manifest["kind"] == "ladder":
        summary["pairs"] = [p for p in manifest["pairs"] if (not args.ladder or p["ladder"] in args.ladder)
                            and (not args.reference or p["reference"] in args.reference)]
    try:
        if manifest["kind"] == "ladder":
            methods = [m for m in args.methods.split(",") if m]
            unknown = set(methods) - set(LADDER_METHODS)
            if unknown or not summary["pairs"]:
                raise ValueError(f"Unknown methods {sorted(unknown)}" if unknown else "No pairs match --ladder")
            # The benchmark measures transfer. EUGLID's completeness (compleasm) and
            # contamination (GTDB) stages run beside it without changing it, and
            # would add hours on vertebrates, so they are treated as uninstalled,
            # as they were on the host of the October runs.
            from tools import branchwater, compleasm
            compleasm.compleasm_binary = branchwater.sourmash_binary = lambda: None
            by_accession = {a["accession"]: a for a in manifest["assemblies"]}
            needed = sorted({p[key] for p in summary["pairs"] for key in ("query", "reference")})
            files = {accession: materialize(by_accession[accession], args.out) for accession in needed}
            for pair in summary["pairs"]:
                print(f"pair {pair['query']} <- {pair['reference']} ({pair['left_out']} left out)", flush=True)
                summary["transfer"].extend(measure_pair(pair, methods, lambda: ladder_pair(
                    pair, by_accession, files, args.out, args.threads, methods, tools,
                    keep=args.keep_intermediates, timeout=args.tool_timeout)))
                if not args.keep_intermediates:
                    # A pair that failed part-way did not reach ladder_pair's own pruning.
                    for name in (f"distance-{pair['reference']}-{pair['query']}",
                                 f"transfer-{pair['reference']}-{pair['query']}"):
                        if (args.out / name).is_dir():
                            prune(args.out / name)
                (args.out / "summary.json").write_text(json.dumps({**summary, "status": "running"}, indent=2) + "\n")
            for row in summary["transfer"]:
                summary["limitations"].extend(f"{row['method']}: {warning}" for warning in row.get("warnings", []))
            summary["limitations"].extend(annotation_notes(summary["transfer"]))
            summary["status"] = "completed"
            write_csv(args.out / "transfer.csv", summary["transfer"])
            figure(args.out / "accuracy.svg", summary["transfer"])
            summary["artifacts"] = {name: sha256_file(args.out / name) for name in ("transfer.csv", "accuracy.svg")}
            return
        files = {a["accession"]: materialize(a, args.out) for a in manifest["assemblies"]}
        references = [a for a in manifest["assemblies"] if a["role"] in ("reference", "both")]
        if not references:
            raise ValueError("Manifest has no references")
        by_accession = {a["accession"]: a for a in manifest["assemblies"]}
        for query in (a for a in manifest["assemblies"] if a["role"] in ("query", "both")):
            rows, comparisons = selection(query, references, files, args.out, args.threads)
            summary["selection"].extend(rows)
            for reference in query.get("transfer_references", []):
                if reference not in comparisons:
                    raise ValueError("Transfer reference is excluded or absent from the reference set")
                summary["transfer"].extend(transfer(query, by_accession[reference], files, args.out, comparisons, args.threads, args.baselines))
        for row in summary["transfer"]:
            summary["limitations"].extend(f"{row['method']}: {warning}" for warning in row.get("warnings", []))
        summary["limitations"].extend(annotation_notes(summary["transfer"]))
        if not summary["selection"]:
            raise ValueError("Manifest has no queries")
        summary["status"] = "completed"
        write_csv(args.out / "selection.csv", summary["selection"])
        write_csv(args.out / "transfer.csv", summary["transfer"])
        figure(args.out / "accuracy.svg", summary["transfer"])
        summary["artifacts"] = {name: sha256_file(args.out / name) for name in ("selection.csv", "transfer.csv", "accuracy.svg")}
    except Exception as exc:
        summary.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        raise
    finally:
        summary["wall_seconds"] = time.monotonic() - started
        (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(args.out / "summary.json")


if __name__ == "__main__":
    main()
