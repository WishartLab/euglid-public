"""The submission's own map: the uploaded assembly drawn as a CGView map.

The results page opens on this map, so a researcher sees the genome they
submitted, in its own sequence names and coordinates, before anything of the
reference's. Every uploaded sequence is on it, aligned or not, with or without
transferred genes. Its layers are what the comparison found on the upload:

- the reference's genes transferred onto it (``genes.json``), coloured by the
  evidence that placed them, and every locus of a gene with several;
- the alignment to the reference (``comparison.json``, alignments of at least
  1 kb), coloured in the comparison's identity steps, with the unaligned
  stretches of at least 10 kb the report lists;
- the candidate assembly differences, at their upload coordinates;
- GC content in windows, measured during the reading-frame pass over the
  upload. A result saved before this map existed no longer holds its upload
  FASTA, so its map is built from the saved artifacts without GC content and
  says so (``layers.gc_content``).

Nothing on the map is predicted: the genes are the reference's annotation,
transferred by homology, and the feature metadata keeps the reference locus and
the evidence for each.

A browser draws a map of about 150,000 features in a few seconds; the pea
upload of 14 October 2026 had 468,497 (308,026 alignment blocks, 65,510
differences) and crashed the tab. ``fit_map`` keeps every gene and unaligned
stretch, but past DRAWN_LIMIT it joins the alignment blocks to one reference
sequence that lie within ALIGNMENT_SPAN_GAP of each other into one drawn
stretch, and draws only the differences of DIFFERENCE_DRAW_MIN or more (their
own size: a deletion is a point on the upload however much it removed), and
of those only the DRAWN_LIMIT largest. ``layers`` says what was drawn; the alignment file, the
Comparison view and the report keep every block and difference.
"""
from __future__ import annotations

import csv
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from services.ComparativeJson import atomic_write_json

MAP_FORMAT = "submission-map-v1"
MAP_FILE = "submission.cgview.json"
CGVIEW_VERSION = "1.6.0"
# Windows for the GC plot: about this many over the whole upload, never
# shorter than the floor.
GC_WINDOWS = 20_000
GC_MIN_WINDOW = 1_000

# Legend entries, in the order the legend lists them, with their colours.
# Transferred genes take a teal ramp by evidence, so they read apart from the
# reference map's strand colours; alignments take the comparison's four
# identity steps (lib/submission/dotplot.js IDENTITY_BINS), so an identity has
# one colour in every view; GC content is black, as on the reference maps.
EVIDENCE_LEGENDS = {
    "nucleotide+protein": "Transferred: nucleotide + protein",
    "nucleotide": "Transferred: nucleotide only",
    "protein": "Transferred: protein only",
}
SEVERAL_LOCI = "Transferred: several loci"
IDENTITY_STEPS = ((99.0, "Aligned ≥ 99%"), (95.0, "Aligned 95–99%"), (90.0, "Aligned 90–95%"),
                  (float("-inf"), "Aligned < 90%"))
IDENTITY_UNRECORDED = "Aligned, identity not recorded"
NOT_ALIGNED = "Not aligned (≥ 10 kb)"
DIFFERENCE_LEGENDS = {"inversion": "Inversion", "translocation": "Translocation",
                      "duplication": "Duplication", "insertion": "Insertion", "deletion": "Deletion"}
GC_CONTENT = "GC Content"
SWATCHES = {
    EVIDENCE_LEGENDS["nucleotide+protein"]: "rgba(15,118,110,1)",
    EVIDENCE_LEGENDS["nucleotide"]: "rgba(63,167,155,1)",
    EVIDENCE_LEGENDS["protein"]: "rgba(147,208,198,1)",
    SEVERAL_LOCI: "rgba(156,163,175,1)",
    "Aligned ≥ 99%": "rgba(13,54,107,1)",
    "Aligned 95–99%": "rgba(28,92,171,1)",
    "Aligned 90–95%": "rgba(57,135,229,1)",
    "Aligned < 90%": "rgba(134,182,239,1)",
    IDENTITY_UNRECORDED: "rgba(148,163,184,1)",
    NOT_ALIGNED: "rgba(203,213,225,1)",
    "Inversion": "rgba(111,66,193,1)",
    "Translocation": "rgba(232,89,12,1)",
    "Duplication": "rgba(166,30,77,1)",
    "Insertion": "rgba(43,138,62,1)",
    "Deletion": "rgba(224,49,49,1)",
    GC_CONTENT: "rgba(0,0,0,1)",
}
# The submission is gold throughout the results page (navy is the reference).
# Neighbouring sequences alternate two golds, so a fragmented assembly's short
# scaffolds stay apart.
SEQUENCE_COLOURS = ("rgba(193,150,50,1)", "rgba(156,122,42,1)")

GENE_SOURCES = ("transferred-gene", "transferred-locus")
# Genes Helixer predicted where no transferred gene is on the same strand
# (services/helixer_merge.py). They are a layer of their own, written to
# helixer.cgview.json once Helixer has finished, and the results page adds it
# to this map; submission.cgview.json itself is never rewritten for it.
LAYER_FORMAT = "submission-map-layer-v1"
HELIXER_SOURCE = "helixer-gene"
HELIXER_LEGEND = "Predicted: Helixer"
SWATCHES[HELIXER_LEGEND] = "rgba(219,39,119,1)"
# Past this many alignment blocks, or differences, a layer is drawn in fewer
# features (fit_map).
DRAWN_LIMIT = 20_000
ALIGNMENT_SPAN_GAP = 50_000
DIFFERENCE_DRAW_MIN = 10_000
ALIGNMENT_SOURCES = ("alignment", "not-aligned")


def gc_window(total_length: int) -> int:
    """The GC plot's window for an upload of ``total_length`` bp."""
    return max(GC_MIN_WINDOW, math.ceil(total_length / GC_WINDOWS))


def gc_readers(lengths: dict[str, int]):
    """Callbacks for ``assess_cds(also_read=...)`` that measure GC in windows
    along every upload sequence, and the dict they fill: contig ->
    ``[(start, stop, gc_or_None), ...]`` in 0-based half-open windows."""
    window = gc_window(sum(lengths.values()))
    windows: dict[str, list] = {}

    def reader(contig):
        def read(sequence):
            starts = range(0, len(sequence), window)
            gc_counts, acgt_counts = _window_counts(sequence, window)
            windows[contig] = [(start, min(len(sequence), start + window), gc / acgt if acgt else None)
                               for start, gc, acgt in zip(starts, gc_counts, acgt_counts)]
        return read

    return {contig: reader(contig) for contig in lengths}, windows, window


def _window_counts(sequence, window):
    """G+C and A+C+G+T counts in consecutive ``window``-base windows (the last
    may be shorter), as plain ints. The full windows are counted as rows of one
    array: four ``str.count`` passes per window took about 2.4 s per 250 Mb,
    this about 0.8 s."""
    starts = range(0, len(sequence), window)
    try:
        bases = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
    except UnicodeEncodeError:
        return _window_counts_by_count(sequence, starts)
    full = len(bases) // window
    gc, acgt = [], []
    for rows in (bases[: full * window].reshape(full, window), bases[full * window:][None, :]):
        if not rows.size:
            continue
        strong = np.count_nonzero((rows == 71) | (rows == 67), axis=1)  # G, C
        weak = np.count_nonzero((rows == 65) | (rows == 84), axis=1)    # A, T
        gc.extend(strong.tolist())
        acgt.extend((strong + weak).tolist())
    return gc, acgt


def _window_counts_by_count(sequence, starts):
    stops = list(starts[1:]) + [len(sequence)]
    gc = [sequence.count("G", a, b) + sequence.count("C", a, b) for a, b in zip(starts, stops)]
    acgt = [g + sequence.count("A", a, b) + sequence.count("T", a, b) for g, a, b in zip(gc, starts, stops)]
    return gc, acgt


def combine_readers(*reader_maps):
    """One ``also_read`` map from several, calling each reader of a contig."""
    combined: dict[str, list] = {}
    for readers in reader_maps:
        for contig, read in readers.items():
            combined.setdefault(contig, []).append(read)

    def chain(reads):
        def read(sequence):
            for each in reads:
                each(sequence)
        return read

    return {contig: chain(reads) for contig, reads in combined.items()}


def _evidence_key(gene) -> str:
    # v1 artifacts predate the protein track: every gene came through the
    # nucleotide alignment.
    return "+".join(gene.get("evidence") or ["nucleotide"])


def _round(value, places=4):
    return None if value is None else round(float(value), places)


def _strand(value) -> int:
    return -1 if value in (-1, "-", "minus") else 1


def _clamp(start, stop, length):
    """A 1-based inclusive span inside a sequence of ``length`` bp."""
    start = min(max(1, int(start)), length)
    return start, min(max(start, int(stop)), length)


def _gene_feature(gene, lengths):
    length = lengths.get(gene.get("contig"))
    if not length:
        return None
    start, stop = _clamp(gene["start"], gene["stop"], length)
    protein = gene.get("protein") or {}
    cds = gene.get("cds") or {}
    meta = {
        "kind": "transferred_gene", "reference_id": gene.get("reference_id"), "gene_id": gene.get("gene_id"),
        "gene_type": gene.get("type"), "product": gene.get("product"), "evidence": _evidence_key(gene),
        "reference_locus": {"contig": gene.get("reference_contig"), "start": gene.get("reference_start"),
                            "stop": gene.get("reference_stop"), "strand": gene.get("reference_strand")},
        "coverage": _round(gene.get("coverage")), "identity": _round(gene.get("identity")),
        "mapq": gene.get("mapq"),
        "protein_identity": _round(protein.get("identity")), "protein_coverage": _round(protein.get("coverage")),
        "protein_frameshifts": protein.get("frameshifts"), "protein_stop_codons": protein.get("stop_codons"),
        "reading_frame": cds.get("status"), "cds_source": cds.get("source"),
        "projected_reading_frame": (cds.get("projected_model") or {}).get("status"),
        "ambiguous_in": gene.get("ambiguous_in"),
        # Other reference genes that matched this locus (one_gene_per_locus).
        "also_matches": [other.get("name") or str(other["reference_id"])
                         for other in gene.get("also_matches") or []] or None,
    }
    span = gene.get("span")
    if span:
        # A protein-only gene's ends, estimated from the reference's untranslated lengths.
        meta.update(coding_span=[span["coding_start"], span["coding_stop"]],
                    untranslated_added=[span["five_prime_bases"], span["three_prime_bases"]])
    feature = {"name": gene.get("name") or str(gene.get("reference_id")), "contig": gene["contig"],
               "start": start, "stop": stop, "strand": _strand(gene.get("strand")),
               "source": "transferred-gene", "legend": EVIDENCE_LEGENDS.get(meta["evidence"], EVIDENCE_LEGENDS["nucleotide"]),
               "meta": {key: value for key, value in meta.items() if value is not None}}
    # A projected multi-exon CDS is drawn as its coding segments; CGView takes
    # the feature's extent from them.
    segments = [_clamp(a, b, length) for a, b in cds.get("segments") or []]
    if len(segments) > 1:
        feature["locations"] = [list(segment) for segment in sorted(segments)]
    return feature


def _locus_features(entry, lengths):
    """Every candidate locus of a gene placed in several places, none chosen."""
    features = []
    placements = entry.get("placements") or []
    for index, locus in enumerate(placements, 1):
        length = lengths.get(locus.get("contig"))
        if not length:
            continue
        start, stop = _clamp(locus["start"], locus["stop"], length)
        meta = {"kind": "several_loci", "reference_id": entry.get("reference_id"), "gene_id": entry.get("gene_id"),
                "gene_type": entry.get("type"), "product": entry.get("product"),
                "evidence": locus.get("evidence"), "identity": _round(locus.get("identity")),
                "locus": index, "loci": len(placements)}
        features.append({"name": entry.get("name") or str(entry.get("reference_id")), "contig": locus["contig"],
                         "start": start, "stop": stop, "strand": _strand(locus.get("strand")),
                         "source": "transferred-locus", "legend": SEVERAL_LOCI,
                         "meta": {key: value for key, value in meta.items() if value is not None}})
    return features


def identity_legend(pident) -> str:
    if pident is None:
        return IDENTITY_UNRECORDED
    return next(label for floor, label in IDENTITY_STEPS if float(pident) >= floor)


def _alignment_feature(alignment, lengths, names):
    query, target = alignment["query"], alignment["target"]
    length = lengths.get(query["chr"])
    if not length:
        return None
    start, stop = _clamp(min(query["start"], query["end"]), max(query["start"], query["end"]), length)
    inverted = alignment.get("strand") == "-"
    name = names.get(target["chr"]) or target["chr"]
    return {"name": f"{name} (inverted)" if inverted else name, "contig": query["chr"], "start": start, "stop": stop,
            "strand": -1 if inverted else 1, "source": "alignment", "legend": identity_legend(alignment.get("pident")),
            "meta": {"kind": "alignment", "reference_contig": target["chr"], "reference_name": names.get(target["chr"]),
                     "reference_start": target["start"], "reference_end": target["end"],
                     "orientation": "-" if inverted else "+", "identity": alignment.get("pident"),
                     "length": alignment.get("length")}}


def _unaligned_feature(row, lengths):
    """A listed unaligned upload stretch, from 0-based half-open ``start``/``end``."""
    length = lengths.get(row["sequence"])
    if not length:
        return None
    start, stop = _clamp(int(row["start"]) + 1, int(row["end"]), length)
    meta = {"kind": "not_aligned", "length": int(row["end"]) - int(row["start"]),
            "gc_fraction_acgt": _round(row.get("gc_fraction_acgt")), "ambiguous_bases": row.get("ambiguous_bases")}
    return {"name": "Not aligned", "contig": row["sequence"], "start": start, "stop": stop, "strand": 1,
            "source": "not-aligned", "legend": NOT_ALIGNED,
            "meta": {key: value for key, value in meta.items() if value is not None}}


def _difference_feature(row, lengths, names):
    """A candidate difference at its upload coordinates (0-based half-open; a
    deletion is a point on the upload and is drawn on the base after it)."""
    upload, reference = row["upload"], row["reference"]
    length = lengths.get(upload["sequence"])
    if not length or row.get("type") not in DIFFERENCE_LEGENDS:
        return None
    start, stop = _clamp(int(upload["start"]) + 1, max(int(upload["end"]), int(upload["start"]) + 1), length)
    label = DIFFERENCE_LEGENDS[row["type"]]
    meta = {"kind": "difference", "type": row["type"], "size": row.get("size"),
            "reference_contig": reference["sequence"], "reference_name": names.get(reference["sequence"]),
            "reference_start": reference["start"], "reference_end": reference["end"],
            "upload_start": upload["start"], "upload_end": upload["end"],
            "orientation": row.get("orientation"), "evidence": row.get("evidence"),
            "note": row.get("note") if row.get("note") not in (None, "", ".") else None}
    return {"name": label, "contig": upload["sequence"], "start": start, "stop": stop, "strand": 1,
            "source": "difference", "legend": label,
            "meta": {key: value for key, value in meta.items() if value is not None}}


def _gc_plot(contigs, windows, gc_fraction):
    """The GC plot in map coordinates: each score holds from its window's
    start to the next, sequence after sequence in upload order."""
    positions, scores = [], []
    offset = 0
    baseline = gc_fraction if gc_fraction is not None else 0.5
    for name, length in contigs:
        for start, _stop, gc in windows.get(name, ()):
            positions.append(offset + start + 1)
            scores.append(round(gc if gc is not None else baseline, 4))
        offset += length
    if not positions:
        return None
    return {"name": GC_CONTENT, "source": "gc-content", "legend": GC_CONTENT,
            "positions": positions, "scores": scores, "baseline": round(baseline, 4),
            "axisMin": min(scores), "axisMax": max(scores)}


def build_map(*, job_id, reference_accession, contigs, genes=(), several_loci=(), alignments=(),
              unaligned=(), differences=(), reference_names=None, gc_windows=None, gc_window_size=None,
              gc_fraction=None, gc_reason=None, built_from="pipeline", genome_name=None):
    """The submission map as a dict: CGView JSON under ``cgview`` with what
    each layer holds under ``layers``.

    ``contigs`` is the upload's ``[(name, length), ...]`` in FASTA order;
    ``genes`` and ``several_loci`` are genes.json's candidates and ambiguous
    entries; ``alignments`` are comparison.json's; ``unaligned`` the upload's
    listed unaligned rows (0-based half-open); ``differences`` the candidate
    differences (0-based half-open); ``gc_windows`` what ``gc_readers`` filled,
    or None when the upload could not be read.
    """
    lengths = dict(contigs)
    if len(lengths) != len(contigs) or not lengths:
        raise ValueError("The submission map needs each upload sequence once")
    names = {accession: name for accession, name in (reference_names or {}).items() if name}

    gene_features = [f for f in (_gene_feature(g, lengths) for g in genes) if f]
    locus_features = [f for entry in several_loci for f in _locus_features(entry, lengths)]
    alignment_features = [f for f in (_alignment_feature(a, lengths, names) for a in alignments) if f]
    unaligned_features = [f for f in (_unaligned_feature(r, lengths) for r in unaligned) if f]
    difference_features = [f for f in (_difference_feature(r, lengths, names) for r in differences) if f]
    plot = _gc_plot(contigs, gc_windows, gc_fraction) if gc_windows is not None else None

    tracks, legend = [], []
    def add_legend(*labels):
        for label in labels:
            if label not in legend:
                legend.append(label)
    if gene_features or locus_features:
        tracks.append({"name": f"Genes transferred from {reference_accession}", "position": "inside",
                       "separateFeaturesBy": "strand", "dataType": "feature", "dataMethod": "source",
                       "dataKeys": list(GENE_SOURCES)})
        add_legend(*[label for label in (*EVIDENCE_LEGENDS.values(), SEVERAL_LOCI)
                     if any(f["legend"] == label for f in (*gene_features, *locus_features))])
    if alignment_features or unaligned_features:
        tracks.append({"name": f"Alignment to {reference_accession}", "position": "inside",
                       "separateFeaturesBy": "none", "dataType": "feature", "dataMethod": "source",
                       "dataKeys": list(ALIGNMENT_SOURCES), "labelPlacement": "inside"})
        add_legend(*[label for label in (*(label for _, label in IDENTITY_STEPS), IDENTITY_UNRECORDED, NOT_ALIGNED)
                     if any(f["legend"] == label for f in (*alignment_features, *unaligned_features))])
    if difference_features:
        tracks.append({"name": "Candidate differences", "position": "inside", "separateFeaturesBy": "none",
                       "dataType": "feature", "dataMethod": "source", "dataKeys": "difference",
                       "labelPlacement": "inside"})
        add_legend(*[label for label in DIFFERENCE_LEGENDS.values()
                     if any(f["legend"] == label for f in difference_features)])
    if plot:
        tracks.append({"name": GC_CONTENT, "position": "inside", "thicknessRatio": 2, "dataType": "plot",
                       "dataMethod": "source", "dataKeys": "gc-content"})
        add_legend(GC_CONTENT)

    cgview = {
        "version": CGVIEW_VERSION, "id": job_id, "name": genome_name or "Your submission",
        "settings": {"format": "circular", "backgroundColor": "white", "showShading": False},
        "backbone": {"color": SEQUENCE_COLOURS[0], "colorAlternate": SEQUENCE_COLOURS[1],
                     "thickness": 18, "decoration": "arc"},
        "sequence": {"contigs": [{"name": name, "length": length, "label": name,
                                  "color": SEQUENCE_COLOURS[index % 2]}
                                 for index, (name, length) in enumerate(contigs)]},
        "legend": {"position": "bottom-right", "items": [{"name": label, "swatchColor": SWATCHES[label]}
                                                         for label in legend]},
        "tracks": tracks,
        "features": [*gene_features, *locus_features, *alignment_features, *unaligned_features,
                     *difference_features],
        "plots": [plot] if plot else [],
    }
    evidence = {}
    for feature in gene_features:
        evidence[feature["meta"]["evidence"]] = evidence.get(feature["meta"]["evidence"], 0) + 1
    payload = {
        "format": MAP_FORMAT, "job_id": job_id, "reference_accession": reference_accession,
        "built_from": built_from, "built_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "coordinate_system": "1-based-inclusive",
        "sequences": {"count": len(contigs), "length": sum(lengths.values())},
        "layers": {
            "transferred_genes": {"recorded": bool(genes) or bool(several_loci), "genes": len(gene_features),
                                  "evidence": evidence, "several_loci_genes": len(several_loci),
                                  "several_loci_features": len(locus_features)},
            "alignment": {"recorded": bool(alignments), "alignments": len(alignment_features),
                          "definition": "comparison.json alignments (at least 1 kb), on the upload"},
            "not_aligned": {"regions": len(unaligned_features), "min_length": 10_000},
            "differences": {"recorded": differences is not None, "count": len(difference_features)},
            "gc_content": {"recorded": plot is not None, "window": gc_window_size if plot else None,
                           "reason": None if plot else gc_reason},
        },
        "cgview": cgview,
    }
    return fit_map(payload)


def _alignment_spans(features, gap):
    """Alignment blocks to one reference sequence on one upload sequence, joined
    across gaps of at most ``gap``, as one feature each."""
    groups = {}
    for feature in features:
        groups.setdefault((feature["contig"], feature["meta"]["reference_contig"]), []).append(feature)
    spans = []
    for group in groups.values():
        group.sort(key=lambda f: (f["start"], f["stop"]))
        run, end = [group[0]], group[0]["stop"]
        for feature in group[1:]:
            if feature["start"] - end - 1 <= gap:
                run.append(feature)
                end = max(end, feature["stop"])
            else:
                spans.append(_span(run))
                run, end = [feature], feature["stop"]
        spans.append(_span(run))
    return spans


def _span(blocks):
    first, meta = blocks[0], blocks[0]["meta"]
    if len(blocks) == 1:
        return first
    orientations = {b["meta"].get("orientation") for b in blocks}
    weighted = [(b["meta"]["identity"], b["meta"].get("length") or b["stop"] - b["start"] + 1)
                for b in blocks if b["meta"].get("identity") is not None]
    identity = (sum(i * n for i, n in weighted) / sum(n for _, n in weighted)) if weighted else None
    name = meta.get("reference_name") or meta["reference_contig"]
    orientation = orientations.pop() if len(orientations) == 1 else "both"
    return {"name": f"{name} (inverted)" if orientation == "-" else name, "contig": first["contig"],
            "start": min(b["start"] for b in blocks), "stop": max(b["stop"] for b in blocks),
            "strand": -1 if orientation == "-" else 1, "source": "alignment", "legend": identity_legend(identity),
            "meta": {"kind": "alignment_span", "reference_contig": meta["reference_contig"],
                     "reference_name": meta.get("reference_name"),
                     "reference_start": min(min(b["meta"]["reference_start"], b["meta"]["reference_end"]) for b in blocks),
                     "reference_end": max(max(b["meta"]["reference_start"], b["meta"]["reference_end"]) for b in blocks),
                     "orientation": orientation, "identity": _round(identity, 2) if identity is not None else None,
                     "blocks": len(blocks),
                     "aligned_length": sum(b["meta"].get("length") or 0 for b in blocks)}}


def fit_map(payload):
    """Fit a map with more than DRAWN_LIMIT alignment blocks or differences to
    what a browser draws (see the module notes). Every other feature is kept,
    and so is a map within the limits; fitting a fitted map changes nothing."""
    cgview, layers = payload["cgview"], payload["layers"]
    features = cgview["features"]
    blocks = [f for f in features if f["source"] == "alignment"]
    differences = [f for f in features if f["source"] == "difference"]
    join = len(blocks) > DRAWN_LIMIT and "drawn" not in layers["alignment"]
    # A map fitted before the count cap may still draw too many differences.
    thin = len(differences) > DRAWN_LIMIT and layers["differences"].get("drawn", {}).get("count", len(differences)) > DRAWN_LIMIT
    if not join and not thin:
        return payload
    replaced = {"alignment"} if join else set()
    if thin:
        replaced.add("difference")
    kept = [f for f in features if f["source"] not in replaced]
    if join:
        spans = _alignment_spans(blocks, ALIGNMENT_SPAN_GAP)
        kept += spans
        layers["alignment"]["drawn"] = {"as": "spans", "count": len(spans), "gap": ALIGNMENT_SPAN_GAP}
    if thin:
        drawn = [f for f in differences if (f["meta"].get("size") or 0) >= DIFFERENCE_DRAW_MIN]
        minimum = DIFFERENCE_DRAW_MIN
        if len(drawn) > DRAWN_LIMIT:
            # Still too many: the largest, down to the smallest size that fits.
            drawn = sorted(drawn, key=lambda f: -(f["meta"].get("size") or 0))[:DRAWN_LIMIT]
            minimum = drawn[-1]["meta"].get("size") or 0
        kept += drawn
        layers["differences"]["drawn"] = {"count": len(drawn), "min_length": minimum}
    cgview["features"] = kept
    present = {f["legend"] for f in kept} | ({GC_CONTENT} if cgview.get("plots") else set())
    cgview["legend"]["items"] = [item for item in cgview["legend"]["items"] if item["name"] in present]
    return payload


def helixer_layer(genes, contigs, evidence=()) -> dict:
    """The Helixer layer for the submission map: one feature per added gene,
    drawn as its coding segments, on a track of its own beside the transferred
    genes, and what Helixer says at each transferred gene's locus, which the
    page shows on that gene's card. ``genes`` and ``evidence`` are
    helixer_merge's added genes and evidence records."""
    lengths = dict(contigs)
    features = []
    for gene in genes:
        length = lengths.get(gene["contig"])
        if not length:
            continue
        start, stop = _clamp(gene["start"], gene["stop"], length)
        cds = gene.get("cds") or {}
        meta = {"kind": "helixer_gene", "helixer_id": gene["id"], "transcript_id": gene.get("transcript_id"),
                "evidence": "helixer", "reading_frame": cds.get("status"),
                "translation_table": cds.get("translation_table"), "protein_length": cds.get("protein_length"),
                "exons": len(gene.get("exons") or []),
                "opposite_strand_of": [g.get("name") or str(g["reference_id"])
                                       for g in gene.get("opposite_strand_of") or []] or None,
                "candidate_locus_of": [g.get("name") or str(g["reference_id"])
                                       for g in gene.get("candidate_locus_of") or []] or None}
        feature = {"name": gene["id"], "contig": gene["contig"], "start": start, "stop": stop,
                   "strand": _strand(gene["strand"]), "source": HELIXER_SOURCE, "legend": HELIXER_LEGEND,
                   "meta": {key: value for key, value in meta.items() if value is not None}}
        segments = [_clamp(a, b, length) for a, b in cds.get("segments") or []]
        if len(segments) > 1:
            feature["locations"] = [list(segment) for segment in sorted(segments)]
        features.append(feature)
    return {"format": LAYER_FORMAT, "layer": "helixer", "coordinate_system": "1-based-inclusive",
            "count": len(features),
            "track": {"name": "Genes predicted by Helixer", "position": "inside", "separateFeaturesBy": "strand",
                      "dataType": "feature", "dataMethod": "source", "dataKeys": HELIXER_SOURCE},
            "legend": [{"name": HELIXER_LEGEND, "swatchColor": SWATCHES[HELIXER_LEGEND]}] if features else [],
            "features": features,
            "evidence": {str(record["reference_id"]): {"status": record["status"],
                                                       "predictions": [p["helixer_id"] for p in record["predictions"]]}
                         for record in evidence}}


def write_map(directory, payload) -> Path:
    path = Path(directory) / MAP_FILE
    atomic_write_json(path, payload)
    return path


# ---------------------------------------------------------------------------
# A saved result: the same map from the artifacts it kept.
# ---------------------------------------------------------------------------

def _read_json(path: Path):
    return json.loads(path.read_text()) if path.is_file() and path.stat().st_size else None


def _unaligned_from_tsv(path: Path):
    """unaligned_regions.tsv's upload rows (1-based inclusive) as 0-based half-open."""
    rows = []
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row.get("side") != "upload":
                continue
            gc = row.get("gc_fraction_acgt")
            rows.append({"sequence": row["sequence"], "start": int(row["start"]) - 1, "end": int(row["end"]),
                         "gc_fraction_acgt": float(gc) if gc not in (None, "", "None") else None,
                         "ambiguous_bases": int(row["ambiguous_bases"]) if row.get("ambiguous_bases") else None})
    return rows


def _differences_from_bedpe(path: Path):
    rows = []
    with path.open() as stream:
        for line in stream:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 14:
                raise ValueError("assembly_differences.bedpe has a short row")
            rows.append({"reference": {"sequence": fields[0], "start": int(fields[1]), "end": int(fields[2])},
                         "upload": {"sequence": fields[3], "start": int(fields[4]), "end": int(fields[5])},
                         "orientation": fields[9], "type": fields[10], "size": int(fields[11]),
                         "evidence": fields[12], "note": fields[13]})
    return rows


def build_from_artifacts(directory, *, job_id) -> dict:
    """The map of a saved result, from the artifacts it holds. The upload
    FASTA is reclaimed once a comparison completes, so there is no GC plot."""
    directory = Path(directory)
    comparison = _read_json(directory / "comparison.json")
    if not comparison:
        raise FileNotFoundError("comparison.json is missing")
    genes = _read_json(directory / "genes.json") or {}
    report = _read_json(directory / "assembly.report.json") or {}
    scan = _read_json(directory / "assembly.scan.json") or {}

    if genes.get("contigs"):
        contigs = [(c["name"], int(c["length"])) for c in genes["contigs"]]
    elif scan.get("contigs"):
        contigs = [(name, int(length)) for name, length in scan["contigs"].items()]
    else:
        contigs = [(c["name"], int(c["length"])) for c in comparison.get("query", {}).get("chromosomes", [])]

    if (directory / "unaligned_regions.tsv").is_file():
        unaligned = _unaligned_from_tsv(directory / "unaligned_regions.tsv")
    else:
        unaligned = [row for row in report.get("alignment", {}).get("upload", {}).get("largest_unaligned_regions", [])]
    differences = (_differences_from_bedpe(directory / "assembly_differences.bedpe")
                   if (directory / "assembly_differences.bedpe").is_file() else None)
    names = {accession: entry.get("name") for accession, entry in (report.get("reference_contigs") or {}).items()}
    statistics = report.get("upload_statistics") or {}
    return build_map(
        job_id=job_id, reference_accession=comparison.get("target", {}).get("id") or report.get("reference_accession"),
        contigs=contigs, genes=genes.get("genes", []), several_loci=genes.get("ambiguous", []),
        alignments=comparison.get("alignments", []), unaligned=unaligned, differences=differences,
        reference_names=names, gc_windows=None, gc_fraction=statistics.get("gc_fraction_acgt"),
        gc_reason="This result was saved before maps were drawn, and its upload FASTA has since been removed.",
        built_from="saved artifacts")
