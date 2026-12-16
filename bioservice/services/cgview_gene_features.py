"""Build the gene-feature layer of a genome's `cgview.json.gz` from gene records.

The map's gene features were built from NCBI's *product* report, which only
answers for a locus that has a RefSeq product: on yeast that drew 136 of 456
non-coding and pseudogene loci (every one of its 299 tRNAs missing), and on
human 1,204 of 17,070 pseudogenes. The GFF3 gene/pseudogene rows are the
authority (they are what NCBI counts in `annotation_info.stats.gene_counts`),
so the layer is one feature per locus, sourced by biotype family so each
family is its own legend entry and can be toggled.

Features are built from the gene records the `genes` rows are made of
(services/gene_records.py), protein-coding included, so a feature and its gene
card name the same transcript, protein and UniProt entry. The layer is replaced
wholesale; nothing else in the JSON is touched: plots, backbone, sequence,
captions, settings, and any feature from another source are left exactly as
they were.

Two bacterial conventions are not carried into eukaryote maps (review §1.3).
Protein-coding loci are filed under "Protein-coding (+ strand)" and
"Protein-coding (− strand)" rather than "CDS - FWD" and "CDS - REV": they are
gene loci, not CDSs, and + and − are how NCBI states the strand. And there is
no GC skew plot: skew locates a bacterium's replication origin and terminus,
while a eukaryotic chromosome fires hundreds of origins. Every map also takes
its legend colours and order from one table (`LEGEND_SWATCHES`), so a family
looks the same on every genome. `tidy_map` brings a map drawn before any of
these changes into line, and every gene-layer rewrite applies the same rules.
"""
from __future__ import annotations

import logging
from typing import Any, Iterable

from services.GFF3GeneStructures import GENE_FAMILIES

logger = logging.getLogger(__name__)

# The sources this module owns. Anything else in `features` (variant glyphs, a
# user track, whatever arrives later) is left untouched.
MANAGED_SOURCES = frozenset({"PROTEIN_CODING", "NON_PROTEIN_CODING", *GENE_FAMILIES})

# Legend entry per family. rRNA and tRNA keep entries of their own because they
# are what a yeast or bacterial map is read for; the rest of the small RNAs
# share one. Colours are in `LEGEND_SWATCHES`.
FAMILY_LEGEND: dict[str, str] = {
    "LNCRNA": "lncRNA",
    "SMALL_RNA": "Small RNA",
    "PSEUDOGENE": "Pseudogene",
    "IG_TCR": "IG/TCR segment",
    "OTHER_RNA": "Other RNA",
}
BIOTYPE_LEGEND: dict[str, str] = {"rRNA": "rRNA", "tRNA": "tRNA"}

# Protein-coding loci, one entry per strand, in NCBI's terms: + is the strand of
# the reference sequence, read with increasing coordinates, and − the other.
# Maps drawn before 5 October 2026 used the bacterial names on the right, in
# the same two colours.
PROTEIN_CODING_PLUS = "Protein-coding (+ strand)"
PROTEIN_CODING_MINUS = "Protein-coding (− strand)"
RETIRED_PROTEIN_CODING_LEGENDS = {"CDS - FWD": PROTEIN_CODING_PLUS, "CDS - REV": PROTEIN_CODING_MINUS}

# Plot sources a eukaryote map no longer carries, with their tracks and legend
# entries.
RETIRED_PLOT_SOURCES = frozenset({"gc-skew"})

# One colour per legend entry, the same on every map, listed in the order the
# legend shows them. The builder this replaced dealt colours from
# `CGViewTemplate.setLegendItems`'s palette in the order families turned up, so
# tRNA was magenta on one map and green on the next, and on two maps in three
# it shared a colour with another family. An entry not listed here (another
# source's features, or old vocabulary on a map no gene pass has rewritten)
# keeps its colour and follows the listed ones.
LEGEND_SWATCHES: dict[str, str] = {
    PROTEIN_CODING_PLUS: "rgba(101,52,252,1)",   # the "CDS - FWD" swatch
    PROTEIN_CODING_MINUS: "rgba(252,52,101,1)",  # the "CDS - REV" swatch
    "lncRNA": "rgba(0,153,153,0.5)",
    "Small RNA": "rgba(0,153,53,0.5)",
    "tRNA": "rgba(153,0,153,0.5)",
    "rRNA": "rgba(75,123,153,0.5)",
    "Other RNA": "rgba(0,0,153,0.5)",
    "IG/TCR segment": "rgba(153,76,0,0.5)",
    "Pseudogene": "rgba(255,165,0,0.5)",
    "GC Content": "rgba(0,0,0,1)",
}
# What an unlisted entry is drawn in when nothing gave it a colour.
_UNLISTED_SWATCH = "rgba(120,120,120,0.5)"

# Feature tracks this module maintains, inside → outside. Protein-coding keeps
# its own track and its strand split; the rest share two, so adding five
# families costs the map one ring rather than five.
GENE_TRACKS: tuple[dict[str, Any], ...] = (
    {
        "name": "Protein-Coding Genes",
        "separateFeaturesBy": "strand",
        "position": "inside",
        "dataType": "feature",
        "dataMethod": "source",
        "dataKeys": "PROTEIN_CODING",
    },
    {
        "name": "Non-Coding Genes",
        "separateFeaturesBy": "strand",
        "position": "inside",
        "dataType": "feature",
        "dataMethod": "source",
        "dataKeys": ["LNCRNA", "SMALL_RNA", "OTHER_RNA", "IG_TCR"],
    },
    {
        "name": "Pseudogenes",
        "separateFeaturesBy": "strand",
        "position": "inside",
        "dataType": "feature",
        "dataMethod": "source",
        "dataKeys": "PSEUDOGENE",
    },
)

# The track the family tracks replace.
_RETIRED_TRACK_NAMES = frozenset({"Non-Protein-Coding Genes"})


def legend_for(biotype: str | None, family: str, orientation: str) -> str:
    """The legend entry a locus is drawn under. Protein-coding loci are told
    apart by strand, by colour as well as by the track's two rows."""
    if family == "PROTEIN_CODING":
        return PROTEIN_CODING_MINUS if orientation == "minus" else PROTEIN_CODING_PLUS
    if biotype in BIOTYPE_LEGEND:
        return BIOTYPE_LEGEND[biotype]
    return FAMILY_LEGEND.get(family, "Other RNA")


def feature_for_locus(locus: dict) -> dict | None:
    """One CGView feature for one gene locus, or None when it cannot be drawn.

    `Gene ID` in `meta` is what a click sends to
    `GET /api/geneAnnotation`, so a locus with no NCBI GeneID is still drawn
    but opens only the fallback card built from this metadata.
    """
    start, stop = locus.get("start"), locus.get("stop")
    contig = locus.get("chromosome_accession")
    if not contig or start is None or stop is None:
        return None

    family = locus.get("biotype_family") or "OTHER_RNA"
    biotype = locus.get("biotype")
    orientation = locus.get("orientation") or "plus"
    name = locus.get("symbol") or locus.get("name") or locus.get("locus_tag") \
        or locus.get("ncbi_gene_id") or locus.get("gene_gff_id") or "unnamed"

    return {
        "type": "CDS" if family == "PROTEIN_CODING" else (biotype or "gene"),
        "name": name,
        "start": int(start),
        "stop": int(stop),
        "strand": -1 if orientation == "minus" else 1,
        "source": family,
        "contig": contig,
        "legend": legend_for(biotype, family, orientation),
        "meta": {
            "Gene Name": locus.get("name") or locus.get("product") or name,
            "Gene Symbol": locus.get("symbol"),
            "Gene ID": locus.get("ncbi_gene_id"),
            "Locus Tag": locus.get("locus_tag"),
            "Gene Type": biotype or family,
            "Protein Accession": locus.get("protein_accession") or "N/A",
            "Product": locus.get("product"),
            "Transcripts": locus.get("transcript_count"),
        },
    }


def feature_for_record(record: dict) -> dict | None:
    """One CGView feature for one gene record (services/gene_records.py).

    The record already carries the representative transcript's accessions and
    any UniProt join, so a protein-coding feature built here agrees with the
    gene card field for field. GO lists are left to the card, which fetches the
    row: 60k features each carrying their terms would weigh down the one JSON
    payload the browser parses whole.
    """
    feature = feature_for_locus({
        "chromosome_accession": record.get("chromosome_accession"),
        "start": record.get("start"),
        "stop": record.get("stop"),
        "biotype_family": record.get("biotype_family"),
        "biotype": record.get("biotype"),
        "orientation": record.get("orientation"),
        "symbol": record.get("symbol"),
        "name": record.get("name"),
        "locus_tag": record.get("locus_tag"),
        "ncbi_gene_id": record.get("gene_id"),
        "gene_gff_id": record.get("gene_gff_id"),
        "protein_accession": record.get("protein_accession"),
    })
    if feature is None:
        return None
    feature["meta"].pop("Transcripts", None)
    feature["meta"].pop("Product", None)
    if record.get("uniprot_accession"):
        feature["meta"]["UniProt Accession"] = record["uniprot_accession"]
    return feature


def replace_gene_features(cgview: dict, features: Iterable[dict]) -> dict:
    """Replace the whole gene layer, protein-coding included, in place.

    Everything this module owns is dropped first, including the old
    `NON_PROTEIN_CODING` layer, so replacing twice gives the same map.
    """
    root = cgview.get("cgview")
    if root is None:
        raise ValueError("not a CGView document: no 'cgview' key")

    existing = root.get("features") or []
    kept = [f for f in existing if f.get("source") not in MANAGED_SOURCES]
    added = list(features)
    counts: dict[str, int] = {}
    for feature in added:
        counts[feature["source"]] = counts.get(feature["source"], 0) + 1

    root["features"] = kept + added
    plots_removed, tracks_removed = _drop_retired_plots(root)
    root["tracks"] = _merged_tracks(root.get("tracks") or [])
    root["legend"] = _merged_legend(root.get("legend") or {}, root["features"], root.get("plots") or [])
    return {
        "features_before": len(existing),
        "features_after": len(root["features"]),
        "by_family": counts,
        "plots_removed": plots_removed,
    }


def tidy_map(cgview: dict) -> dict:
    """Bring a stored map to the eukaryote conventions, in place.

    Drops the GC skew plot and its track, renames "CDS - FWD" and "CDS - REV"
    to "Protein-coding (+ strand)" and "Protein-coding (− strand)", and
    rebuilds the legend from what is drawn, in the colours and order of
    `LEGEND_SWATCHES`. Features, positions and every other section are
    untouched. A map that is already tidy comes back with `changed` false, so
    a rerun rewrites nothing.
    """
    root = cgview.get("cgview")
    if root is None:
        raise ValueError("not a CGView document: no 'cgview' key")

    items_before = [dict(item) for item in (root.get("legend") or {}).get("items") or []]
    plots_removed, tracks_removed = _drop_retired_plots(root)
    relabelled = 0
    for feature in root.get("features") or []:
        renamed = RETIRED_PROTEIN_CODING_LEGENDS.get(feature.get("legend"))
        if renamed:
            feature["legend"] = renamed
            relabelled += 1
    root["legend"] = _merged_legend(root.get("legend") or {}, root.get("features") or [], root.get("plots") or [])
    items_after = root["legend"]["items"]
    colours_before = {item.get("name"): item.get("swatchColor") for item in items_before}
    recoloured = sum(1 for item in items_after
                     if item["name"] in colours_before and colours_before[item["name"]] != item.get("swatchColor"))
    return {
        "changed": bool(plots_removed or tracks_removed or relabelled or items_before != items_after),
        "plots_removed": plots_removed,
        "tracks_removed": tracks_removed,
        "features_relabelled": relabelled,
        "legend_recoloured": recoloured,
        "legend_before": [str(item["name"]) for item in items_before if item.get("name")],
        "legend_after": [str(item["name"]) for item in items_after],
    }


def _retired_plot(plot: dict) -> bool:
    return plot.get("source") in RETIRED_PLOT_SOURCES or plot.get("name") in RETIRED_PLOT_SOURCES


def _retired_plot_track(track: dict) -> bool:
    """A plot track that shows nothing but retired plots."""
    if track.get("dataType") != "plot":
        return False
    keys = track.get("dataKeys")
    keys = [keys] if isinstance(keys, str) else list(keys or [])
    return bool(keys) and all(key in RETIRED_PLOT_SOURCES for key in keys)


def _drop_retired_plots(root: dict) -> tuple[int, int]:
    """Remove retired plots and the tracks that draw them. Returns how many of each."""
    plots = root.get("plots") or []
    tracks = root.get("tracks") or []
    kept_plots = [p for p in plots if not _retired_plot(p)]
    kept_tracks = [t for t in tracks if not _retired_plot_track(t)]
    if "plots" in root:
        root["plots"] = kept_plots
    if "tracks" in root:
        root["tracks"] = kept_tracks
    return len(plots) - len(kept_plots), len(tracks) - len(kept_tracks)


def _merged_tracks(tracks: list[dict]) -> list[dict]:
    """The gene tracks this module owns, then everything else in its order.

    Plot tracks (GC content) and anything a later pass adds keep their place
    after the gene rings, which is where they already sit.
    """
    others = [
        t for t in tracks
        if t.get("name") not in _RETIRED_TRACK_NAMES
        and t.get("name") not in {g["name"] for g in GENE_TRACKS}
    ]
    return [dict(track) for track in GENE_TRACKS] + others


def _merged_legend(legend: dict, features: list[dict], plots: list[dict]) -> dict:
    """The legend for what is actually on the map.

    Every value a feature or a plot refers to gets an item. A listed entry
    takes its colour and place from `LEGEND_SWATCHES`; any other feature entry
    keeps the colour it had and follows them in the order it first appears,
    and plot entries come last. Items nothing refers to any more are dropped:
    the old vocabulary (`PROTEIN_CODING`, `ncRNA`, `miscRNA`, `PSEUDO`)
    overlaps the family names that replace it, and a legend that lists both
    twice over is worse than one that lists what is drawn.
    """
    existing = {item.get("name"): item for item in (legend.get("items") or [])}
    drawn = dict.fromkeys(feature["legend"] for feature in features if feature.get("legend"))
    plotted = dict.fromkeys(
        plot[key] for plot in plots for key in ("legend", "legendPositive", "legendNegative") if plot.get(key)
    )
    rank = {name: i for i, name in enumerate(LEGEND_SWATCHES)}
    names = sorted(drawn, key=lambda name: rank.get(name, len(rank)))
    names += [name for name in plotted if name not in drawn]

    items = []
    for name in names:
        item = dict(existing.get(name) or {}, name=name)
        if name in LEGEND_SWATCHES:
            item["swatchColor"] = LEGEND_SWATCHES[name]
        elif not item.get("swatchColor"):
            item["swatchColor"] = _UNLISTED_SWATCH
        items.append(item)

    merged = dict(legend)
    merged["items"] = items
    return merged
