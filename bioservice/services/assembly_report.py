"""Full-resolution assembly metrics and conservative, interoperable exports."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
from urllib.parse import quote

import numpy as np

from services.submission_genes import CIGAR_OPS, cigar_arrays
from services.ComparativeJson import atomic_write_json
from services.assembly_differences import difference_summary, write_bedpe
from services.assembly_metadata import ORGANELLE_MOLECULE_TYPES

REPORT_FORMAT = "assembly-report-v4"
_V1_FILES = ("assembly.report.json", "run.receipt.json", "alignment.paf",
             "transferred_genes.gff3", "candidate_genes.tsv", "ambiguous_genes.tsv",
             "unsupported_genes.tsv")
_V3_FILES = (*_V1_FILES, "unaligned_regions.tsv", "assembly_differences.bedpe")
# Files a completed result of each report format must hold. v1 listed every
# unaligned interval inside the JSON; v2 lists the long ones in a TSV; v3 adds
# the candidate assembly differences as BEDPE; v4 adds the submission's own map
# (services/submission_map.py) and splits identity into its columns.
REPORT_FILES_BY_FORMAT = {"assembly-report-v1": _V1_FILES,
                          "assembly-report-v2": (*_V1_FILES, "unaligned_regions.tsv"),
                          "assembly-report-v3": _V3_FILES,
                          "assembly-report-v4": (*_V3_FILES, "submission.cgview.json")}
REPORT_FILES = REPORT_FILES_BY_FORMAT[REPORT_FORMAT]
# Unaligned stretches at least this long are listed, with GC on the upload;
# shorter ones, overwhelmingly indels inside alignments, are only counted. The
# JSON report carries the longest few per side and the TSV carries them all, so
# neither grows with divergence.
UNALIGNED_POLICY = {"min_listed_length": 10_000, "largest_in_report": 100}
# One uploaded sequence (a single chromosome, say) is compared with the
# reference sequences that receive at least this share of its aligned span. The
# reference side of the report covers only those, so the rest of the reference
# does not read as unaligned or as unsupported genes.
SINGLE_SEQUENCE_SCOPE = {"min_share_of_aligned_span": 0.1}


def report_files(report_format):
    """Required artifacts for a saved result's report format (v2 when unknown)."""
    return REPORT_FILES_BY_FORMAT.get(report_format, REPORT_FILES)


def single_sequence_scope(records, min_share=SINGLE_SEQUENCE_SCOPE["min_share_of_aligned_span"]):
    """The reference sequences one uploaded sequence is compared with: those
    receiving at least ``min_share`` of its aligned span, or else the largest."""
    spans = Counter()
    for record in records:
        spans[record.target_name] += record.query_end - record.query_start + 1
    if not spans:
        return []
    total = sum(spans.values())
    chosen = sorted(name for name, span in spans.items() if span >= min_share * total)
    return chosen or [max(spans, key=lambda name: (spans[name], name))]


def scope_section(reference_scope):
    """What the report's reference side covers: the whole reference, or the
    reference sequences a single uploaded sequence aligns to."""
    if reference_scope is None:
        return {"kind": "assembly"}
    share = SINGLE_SEQUENCE_SCOPE["min_share_of_aligned_span"]
    return {"kind": "single_sequence", "reference_sequences": list(reference_scope),
            "rule": f"Reference sequences receiving at least {share:.0%} of the upload's aligned span",
            "definition": ("One sequence was uploaded, so the reference side covers only the reference "
                           "sequences it aligns to; completeness, which describes whole assemblies, is not assessed")}


def union(intervals):
    """Merge 0-based half-open intervals, including adjacent intervals."""
    merged = []
    for lo, hi in sorted(intervals):
        if lo >= hi:
            continue
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = max(hi, merged[-1][1])
        else:
            merged.append([lo, hi])
    return merged


def interval_length(intervals):
    return sum(hi - lo for lo, hi in union(intervals))


def aligned_runs(record, large_indels=None, min_indel=None, tally=None):
    """The record's matched or mismatched bases as merged runs on each side.

    A CIGAR walks both sequences monotonically, so consecutive = and X
    operations touch and are merged as they come. A deletion breaks only the
    reference run and an insertion only the upload run: each side holds about
    one run per indel instead of one interval per mismatch. Insertions and
    deletions of at least ``min_indel`` bp are appended to ``large_indels`` as
    ``(record, op, t0, t1, q0, q1)``, for the differences, in the same pass.
    ``tally``, a Counter, adds up the bases of each operation and the number of
    insertions and deletions.

    Computed over the whole CIGAR at once (``cigar_arrays``): a run continues
    while each = or X operation starts where the previous one ended on that
    side, exactly as walking the operations one by one merged them.
    """
    t0, t1, q0, q1, ops = cigar_arrays(record)
    length = np.maximum(t1 - t0, np.abs(q1 - q0))
    if tally is not None:
        for code, op in enumerate(CIGAR_OPS):
            chosen = ops == code
            count = int(chosen.sum())
            if count:
                tally[op] += int(length[chosen].sum())
                if op in ("I", "D"):
                    tally[f"{op} events"] += count
    if large_indels is not None:
        wanted = np.flatnonzero((ops >= 2) & (length >= min_indel))
        large_indels.extend((record, CIGAR_OPS[op], a, b, c, d) for op, a, b, c, d in zip(
            ops[wanted].tolist(), t0[wanted].tolist(), t1[wanted].tolist(),
            q0[wanted].tolist(), q1[wanted].tolist()))
    aligned = ops <= 1
    if not aligned.any():
        return [], []
    t0, t1, q0, q1 = t0[aligned], t1[aligned], q0[aligned], q1[aligned]
    target = _runs(t0, t1, t0[1:] != t1[:-1])
    if record.strand == "+":
        query = _runs(q0, q1, q0[1:] != q1[:-1])
    else:
        # Reverse: the upload is walked downwards, so a run grows at its start.
        lo, hi = q1, q0
        new = hi[1:] != lo[:-1]
        starts = np.concatenate(([0], np.flatnonzero(new) + 1))
        last = np.concatenate((starts[1:] - 1, [len(lo) - 1]))
        query = np.column_stack((lo[last], hi[starts])).tolist()
    return target, query


def _runs(lo, hi, breaks):
    """Merge consecutive ``[lo, hi)`` segments into runs, starting a new run
    where ``breaks`` (one entry per segment after the first) is true."""
    starts = np.concatenate(([0], np.flatnonzero(breaks) + 1))
    last = np.concatenate((starts[1:] - 1, [len(lo) - 1]))
    return np.column_stack((lo[starts], hi[last])).tolist()


def _side(lengths, intervals, min_listed):
    """Per-sequence aligned totals, and every unaligned stretch of ``min_listed`` bp or more."""
    rows, listed = [], []
    for name, length in lengths.items():
        aligned = gaps = 0
        last, before = 0, len(listed)
        for start, stop in union(intervals[name]) + [[length, length]]:
            if start > last:
                gaps += 1
                if start - last >= min_listed:
                    listed.append((name, last, start))
            aligned += stop - start
            last = stop
        rows.append({"name": name, "length": length, "aligned_bases": aligned,
                     "aligned_fraction": aligned / length, "unaligned_bases": length - aligned,
                     "unaligned_gaps": gaps, "listed_unaligned_regions": len(listed) - before})
    total = sum(lengths.values())
    aligned = sum(row["aligned_bases"] for row in rows)
    return {"length": total, "aligned_bases": aligned,
            "aligned_fraction": aligned / total if total else None,
            "unaligned_bases": total - aligned, "unaligned_gaps": sum(row["unaligned_gaps"] for row in rows),
            "listed_unaligned_regions": len(listed),
            "listed_unaligned_bases": sum(stop - start for _name, start, stop in listed),
            "contigs": rows}, listed


def alignment_metrics(records, query_lengths, target_lengths, check_deadline=lambda: None,
                      min_listed=UNALIGNED_POLICY["min_listed_length"], min_indel=None, reference_scope=None):
    """Return ``(metrics, regions)``: the report's alignment section, and the
    unaligned regions of at least ``min_listed`` bp on each side as 0-based
    half-open ``(sequence, start, end)`` tuples. With ``min_indel``, regions
    also carries ``indels``: every CIGAR insertion or deletion that long. With
    ``reference_scope``, the reference side covers only those sequences."""
    large_indels = [] if min_indel else None
    queries, targets = defaultdict(list), defaultdict(list)
    pairs = defaultdict(lambda: {"query": [], "target": [], "alignments": 0})
    histogram = [0] * 20
    matches = columns = 0
    operations = Counter()
    for record in records:
        check_deadline()
        if not 0 <= record.matches <= record.block_length or record.block_length <= 0:
            raise ValueError("Invalid match/block counts in PAF")
        pair = pairs[(record.query_name, record.target_name, record.strand)]
        pair["alignments"] += 1
        # Only paired =/X bases count as aligned: insertions/deletions remain
        # unaligned on the consuming side, even within an alignment's envelope.
        target_runs, query_runs = aligned_runs(record, large_indels, min_indel, operations)
        targets[record.target_name].extend(target_runs)
        queries[record.query_name].extend(query_runs)
        pair["target"].extend(target_runs)
        pair["query"].extend(query_runs)
        matches += record.matches
        columns += record.block_length
        histogram[min(19, int(record.matches / record.block_length * 20))] += 1
    correspondence = []
    for (query, target, strand), pair in sorted(pairs.items()):
        q, t = interval_length(pair["query"]), interval_length(pair["target"])
        correspondence.append({"upload_contig": query, "reference_contig": target,
            "orientation": strand, "alignments": pair["alignments"],
            "upload_aligned_bases": q, "reference_aligned_bases": t,
            "upload_fraction": q / query_lengths[query], "reference_fraction": t / target_lengths[target]})
    reference_lengths = (target_lengths if reference_scope is None
                         else {name: target_lengths[name] for name in reference_scope})
    upload, upload_regions = _side(query_lengths, queries, min_listed)
    reference, reference_regions = _side(reference_lengths, targets, min_listed)
    substituted = operations["="] + operations["X"]
    metrics = {"coordinate_system": "0-based-half-open", "alignment_count": len(records),
        "aligned_definition": "Union of bases in full-resolution CIGAR = or X operations; gaps excluded",
        "unaligned_definition": (f"A gap is a maximal stretch outside every aligned run. Gaps of at least "
                                 f"{min_listed:,} bp are listed; shorter ones, mostly indels, are counted"),
        "upload": upload, "reference": reference,
        "identity": {"definition": "PAF column 10 / column 11 (matching bases / alignment columns, gaps included)",
            "weighted_mean": matches / columns if columns else None,
            "weighting": "alignment columns; overlapping records contribute separately to identity only",
            "distribution": [{"lower": i / 20, "upper": (i + 1) / 20,
                              "count": n} for i, n in enumerate(histogram)],
            "bins": "left closed, right open; final bin includes 1",
            # The same columns without the insertions and deletions: the
            # identity at aligned bases, which is what a k-mer ANI estimates.
            "excluding_indels": operations["="] / substituted if substituted else None,
            "excluding_indels_definition": ("Matching bases / (matching + mismatched bases), from the CIGAR's = and X "
                                            "operations; insertion and deletion columns are left out"),
            "columns": {"matching": operations["="], "mismatched": operations["X"],
                        "inserted": operations["I"], "deleted": operations["D"],
                        "insertions": operations["I events"], "deletions": operations["D events"]}},
        "correspondence": correspondence}
    regions = {"upload": upload_regions, "reference": reference_regions}
    if large_indels is not None:
        regions["indels"] = large_indels
    return metrics, regions


def region_readers(regions):
    """Callbacks for ``assess_cds(also_read=...)`` that measure each listed
    upload region's composition, and the dict they fill, keyed by region."""
    by_contig = defaultdict(list)
    for contig, start, stop in regions:
        by_contig[contig].append((start, stop))
    composition = {}

    def reader(contig):
        def read(sequence):
            for start, stop in by_contig[contig]:
                piece = sequence[start:stop]
                counts = {base: piece.count(base) for base in "ACGT"}
                acgt = sum(counts.values())
                composition[(contig, start, stop)] = {
                    "gc_fraction_acgt": (counts["G"] + counts["C"]) / acgt if acgt else None,
                    "ambiguous_bases": len(piece) - acgt}
        return read

    return {contig: reader(contig) for contig in by_contig}, composition


def unaligned_rows(regions, composition):
    """Listed regions as rows, each upload region with its measured composition."""
    missing = [region for region in regions["upload"] if region not in composition]
    if missing:
        raise ValueError("Upload FASTA no longer contains a contig with unaligned regions")
    upload = [{"sequence": contig, "start": start, "end": stop, "length": stop - start,
               **composition[(contig, start, stop)]} for contig, start, stop in regions["upload"]]
    reference = [{"sequence": contig, "start": start, "end": stop, "length": stop - start}
                 for contig, start, stop in regions["reference"]]
    return {"upload": upload, "reference": reference}


def organellar_sequences(metrics, reference_contigs):
    """Upload sequences whose aligned bases go mostly (at least half) to one of
    the reference's organelle contigs (mitochondrion, plastid and so on)."""
    kinds = {c["accession"]: c.get("molecule_type") for c in reference_contigs or []}
    lengths = {row["name"]: row["length"] for row in metrics["upload"]["contigs"]}
    by_upload = defaultdict(Counter)
    for row in metrics["correspondence"]:
        by_upload[row["upload_contig"]][row["reference_contig"]] += row["upload_aligned_bases"]
    found = []
    for upload, targets in by_upload.items():
        total = sum(targets.values())
        target, bases = max(targets.items(), key=lambda item: (item[1], item[0]))
        if kinds.get(target) in ORGANELLE_MOLECULE_TYPES and total and bases * 2 >= total:
            found.append({"sequence": upload, "length": lengths.get(upload), "reference": target,
                          "molecule_type": kinds[target], "share_of_aligned": bases / total})
    return {"definition": "Upload sequences with at least half their aligned bases on a reference organelle contig",
            "count": len(found), "bases": sum(row["length"] or 0 for row in found), "sequences": found}


def gene_outcomes(gene_index, payload, target_lengths, scope=None):
    """Outcomes by reference chromosome, and the reference genes not
    transferred: those without a qualifying placement, and those whose locus
    another reference gene holds (``shared_locus``, one_gene_per_locus).
    With ``scope`` (a single uploaded sequence), a gene outside it counts only
    when the upload carries it: elsewhere, no placement is not evidence."""
    candidates = {g["reference_id"]: g for g in payload["genes"]}
    ambiguous = {g["reference_id"]: g for g in payload["ambiguous"]}
    shared = {g["reference_id"]: g for g in payload.get("shared_locus") or []}
    chromosomes = defaultdict(lambda: {"outcomes": Counter(), "evidence": Counter(), "cds_status": Counter()})
    unsupported = []
    for gene_id, reference in gene_index.items():
        gene = candidates.get(gene_id) or ambiguous.get(gene_id)
        if scope is not None and not gene and gene_id not in shared and reference["contig"] not in scope:
            continue
        row = chromosomes[reference["contig"]]
        outcome = "candidate" if gene_id in candidates else "ambiguous" if gene \
            else "shared_locus" if gene_id in shared else "unsupported"
        row["outcomes"][outcome] += 1
        if outcome == "shared_locus":
            unsupported.append(shared[gene_id])
        elif gene:
            row["evidence"]["+".join(gene.get("evidence", ["nucleotide"]))] += 1
            if gene_id in candidates:
                row["cds_status"][gene["cds"]["status"]] += 1
        else:
            unsupported.append({"reference_id": gene_id, "name": reference.get("name"),
                "reference_contig": reference["contig"], "reference_start": reference["start"],
                "reference_stop": reference["stop"],
                "reason": "reference_contig_not_in_fasta" if reference["contig"] not in target_lengths
                          else "reference_crosses_sequence_origin" if reference["stop"] > target_lengths[reference["contig"]]
                          else "no_qualifying_placement",
                "evidence": [], "cds": {"status": "not_assessed"}})
    return dict(chromosomes), unsupported


def _write_unaligned_tsv(path, unaligned, check_deadline):
    """Every listed unaligned region, 1-based inclusive like the gene tables."""
    fields = ("side", "sequence", "start", "end", "length", "gc_fraction_acgt", "ambiguous_bases")
    with path.with_suffix(".tmp").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for side in ("upload", "reference"):
            for row in unaligned[side]:
                check_deadline()
                gc = row.get("gc_fraction_acgt")
                writer.writerow({**row, "side": side, "start": row["start"] + 1,
                                 "gc_fraction_acgt": "" if gc is None else round(gc, 4)})
    path.with_suffix(".tmp").replace(path)


def write_exports(directory, payload, unsupported, unaligned=None, check_deadline=lambda: None, proteins=None):
    directory = Path(directory)
    if unaligned is not None:
        _write_unaligned_tsv(directory / "unaligned_regions.tsv", unaligned, check_deadline)
    fields = ("reference_id", "name", "reference_contig", "reference_start", "reference_stop",
              "contig", "start", "stop", "strand", "evidence", "cds_status", "reason", "placements",
              "also_matches", "locus_gene")
    for filename, rows in (("candidate_genes.tsv", payload["genes"]),
                           ("ambiguous_genes.tsv", payload["ambiguous"]),
                           ("unsupported_genes.tsv", unsupported)):
        path = directory / filename
        with path.with_suffix(".tmp").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fields, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            for gene in rows:
                check_deadline()
                writer.writerow({**gene, "evidence": ",".join(gene.get("evidence", [])),
                    "cds_status": gene.get("cds", {}).get("status"),
                    "placements": json.dumps(gene["placements"], separators=(",", ":")) if "placements" in gene else "",
                    # Reference genes sharing this gene's locus, and for one of those, the gene holding it.
                    "also_matches": ",".join(str(other.get("name") or other["reference_id"])
                                             for other in gene.get("also_matches") or []),
                    "locus_gene": (gene.get("locus_gene") or {}).get("name") or ""})
        path.with_suffix(".tmp").replace(path)
    _write_gff(directory / "transferred_genes.gff3", payload, check_deadline)
    if proteins is not None:
        _write_proteins(directory / PROTEINS_FILE, payload["genes"], proteins, check_deadline)


PROTEINS_FILE = "transferred_proteins.faa"
_escape = lambda value: quote(str(value), safe=".:^*$@!+_?-|")


def _phases(segments, strand):
    """GFF3 phase of each CDS segment (bases to skip to reach a codon start),
    counted in the direction of transcription; returned in segment order."""
    ordered = sorted(segments, key=lambda seg: seg[0], reverse=strand == -1)
    phases, done = {}, 0
    for start, stop in ordered:
        phases[(start, stop)] = (3 - done % 3) % 3
        done += stop - start + 1
    return [phases[(start, stop)] for start, stop in segments]


def _write_gff(path, payload, check_deadline):
    """Every transferred gene, and for each with an assessed coding model its
    mRNA, exons and CDS. ``valid_ORF`` says whether the model reads intact; a
    disrupted copy's model is written and flagged, not left out. Exons are the
    coding segments: the reference's untranslated exons are not transferred."""
    def row(contig, kind, start, stop, strand, attrs, phase="."):
        # A list is a GFF3 multi-valued attribute: each value escaped, commas between.
        value_of = lambda value: ",".join(map(_escape, value)) if isinstance(value, list) else _escape(value)
        return "\t".join([_escape(contig), "EUGLID", kind, str(start), str(stop), ".",
                          "+" if strand == 1 else "-", str(phase),
                          ";".join(f"{key}={value_of(value)}" for key, value in attrs.items() if value is not None)]) + "\n"

    with path.with_suffix(".tmp").open("w") as stream:
        stream.write("##gff-version 3\n# Coordinates: 1-based inclusive. Genes transferred from the reference by "
                     "homology, not predicted. valid_ORF=false marks a coding model that does not read intact on "
                     "the upload (see reading_frame). Exons are the coding segments; untranslated exons are not "
                     "transferred. also_matches names other reference genes that matched the same locus.\n")
        for contig in payload["contigs"]:
            stream.write(f"##sequence-region {_escape(contig['name'])} 1 {contig['length']}\n")
        for gene in payload["genes"]:
            check_deadline()
            cds = gene.get("cds") or {}
            status, segments = cds.get("status"), sorted(cds.get("segments") or [])
            modelled = bool(segments) and status not in (None, "not_assessed")
            gene_id = f"candidate_{gene['reference_id']}"
            attrs = {"ID": gene_id, "Name": gene["name"], "reference_id": gene["reference_id"],
                     "gene_biotype": (gene.get("type") or "").lower() or None, "product": gene.get("product"),
                     "evidence": ",".join(gene["evidence"]), "reading_frame": status,
                     "valid_ORF": ("true" if status == "intact" else "false") if modelled else None,
                     "cds_source": cds.get("source") if modelled else None,
                     "also_matches": [str(other.get("name") or other["reference_id"])
                                      for other in gene.get("also_matches") or []] or None,
                     "Note": "candidate homologous gene span"}
            if gene.get("span"):
                attrs.update(coding_span=f"{gene['span']['coding_start']}-{gene['span']['coding_stop']}",
                             Note="candidate homologous gene span; ends estimated from the reference gene's "
                                  "untranslated lengths")
            stream.write(row(gene["contig"], "gene", gene["start"], gene["stop"], gene["strand"], attrs))
            if not modelled:
                continue
            rna_id = f"{gene_id}.mRNA"
            stream.write(row(gene["contig"], "mRNA", segments[0][0], segments[-1][1], gene["strand"],
                             {"ID": rna_id, "Parent": gene_id, "Name": gene["name"]}))
            for number, (start, stop) in enumerate(segments, 1):
                stream.write(row(gene["contig"], "exon", start, stop, gene["strand"],
                                 {"ID": f"{rna_id}.exon{number}", "Parent": rna_id}))
            for (start, stop), phase in zip(segments, _phases(segments, gene["strand"])):
                stream.write(row(gene["contig"], "CDS", start, stop, gene["strand"],
                                 {"ID": f"{gene_id}.CDS", "Parent": rna_id}, phase))
    path.with_suffix(".tmp").replace(path)


def _write_proteins(path, genes, proteins, check_deadline):
    """The protein of every transferred gene that reads intact, translated from
    the upload under the gene's genetic code, named by its GFF3 gene ID."""
    with path.with_suffix(".tmp").open("w") as stream:
        for gene in genes:
            check_deadline()
            protein = proteins.get(gene["reference_id"])
            if not protein:
                continue
            description = " ".join(f"{key}={value}" for key, value in (
                ("gene", gene["name"]), ("reference_protein", gene.get("protein_accession")),
                ("locus", f"{gene['contig']}:{gene['cds']['segments'][0][0]}-{gene['cds']['segments'][-1][1]}"
                          f"({'+' if gene['strand'] == 1 else '-'})")) if value)
            stream.write(f">candidate_{gene['reference_id']} {description}\n")
            for i in range(0, len(protein), 60):
                stream.write(protein[i:i + 60] + "\n")
    path.with_suffix(".tmp").replace(path)


def write_report(directory, *, job_id, reference, metrics, upload_scan, reference_scan,
                 gene_index, gene_payload, target_lengths, unaligned, differences, completeness=None,
                 contamination=None, reference_contigs=None, matching=None, reference_scope=None,
                 check_deadline=lambda: None, proteins=None, gene_order=None):
    chromosomes, unsupported = gene_outcomes(gene_index, gene_payload, target_lengths,
                                             None if reference_scope is None else set(reference_scope))
    write_exports(directory, gene_payload, unsupported, unaligned, check_deadline, proteins)
    write_bedpe(Path(directory) / "assembly_differences.bedpe", differences, check_deadline)
    largest = UNALIGNED_POLICY["largest_in_report"]
    for side in ("upload", "reference"):
        metrics[side]["largest_unaligned_regions"] = sorted(
            unaligned[side], key=lambda row: (-row["length"], row["sequence"], row["start"]))[:largest]
    matching = matching or {}
    catalogue = matching.get("catalogue") or {}
    report = {"format": REPORT_FORMAT, "job_id": job_id, "reference_accession": reference,
        "unaligned_policy": UNALIGNED_POLICY,
        "outcome": "completed", "reference_search": {
            "scope": catalogue.get("scope"), "count": catalogue.get("count"),
            "identity_sha256": catalogue.get("identity_sha256"), "release": catalogue.get("release"),
            "selected_candidate": next((c for c in matching.get("candidates", []) if c["accession"] == reference), None)},
        "scope": scope_section(reference_scope),
        "upload_statistics": upload_scan["statistics"],
        "reference_statistics": reference_scan["statistics"], "alignment": metrics,
        "differences": difference_summary(differences),
        "completeness": completeness,
        "contamination": contamination,
        # Display names and molecule types, keyed by accession, for the page.
        "reference_contigs": {c["accession"]: {"name": c.get("name"), "molecule_type": c.get("molecule_type")}
                              for c in reference_contigs or []},
        "organelles": organellar_sequences(metrics, reference_contigs),
        "gene_summary": gene_payload["summary"], "genes_by_reference_chromosome": chromosomes,
        "protein_track": gene_payload["protein_track"],
        # Synteny from the order of the transferred genes; the blocks are in comparison.json.
        "gene_order": None if gene_order is None else {
            key: gene_order[key] for key in ("genes", "genes_in_blocks", "default", "reason")}
            | {"blocks": len(gene_order["blocks"]), "method": gene_order["policy"]["method"]},
        "limitations": ["Unaligned sequence and unsupported genes do not establish novelty, contamination or biological absence.",
            "Placement is unique only among reported qualifying primary nucleotide alignments; secondary hits were suppressed."],
        "links": {"comparison": f"/results/{job_id}#assembly-comparison",
                  "candidates": f"/results/{job_id}#candidate-genes"},
        "downloads": None}
    if reference_scope is not None:
        report["limitations"].append("One sequence was uploaded: it is compared with the reference sequences it "
                                     "aligns to, and the rest of the reference is outside this comparison.")
    report["downloads"] = _downloads(directory, report)
    atomic_write_json(Path(directory) / "assembly.report.json", report)
    return report


def fill_completeness(directory, section):
    """Put completeness into a report published while it was still running
    (its section's status "running"), with the files it added to the downloads."""
    path = Path(directory) / "assembly.report.json"
    report = json.loads(path.read_text())
    report["completeness"] = section
    report["downloads"] = _downloads(directory, report)
    atomic_write_json(path, report)
    return report


def _downloads(directory, report):
    names = list(REPORT_FILES) + ["genes.json"]
    if report["protein_track"]["status"] == "completed":
        names.append("protein_alignment.gff3")
    names += [name for name in (PROTEINS_FILE, "busco_full_table.tsv", "completeness_upload.log",
                                "completeness_reference.log", "contamination.tsv") if (Path(directory) / name).is_file()]
    return names
