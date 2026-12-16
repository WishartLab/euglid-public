"""Bringing stored maps to the eukaryote conventions: no GC skew,
"Protein-coding (+ strand)" / "(− strand)" instead of the bacterial
"CDS - FWD" / "CDS - REV", and one legend palette and order on every map."""
from __future__ import annotations

import copy
import gzip
import json
import os

import pytest

from config import settings
from pipelines import tidy_map as tidy_pipeline
from schemas import TidyMapRequest
from services.CGViewTemplate import getTemplate
from services.cgview_gene_features import feature_for_locus, replace_gene_features, tidy_map

GREY = "rgba(120,120,120,0.5)"


def stored_map():
    """A reference map as shipped before 5 October 2026 (yeast's, cut down)."""
    return {"cgview": {
        "version": "1.1.0",
        "sequence": {"contigs": [{"id": "NC_001133.9", "name": "NC_001133.9", "length": 230218}]},
        "features": [
            {"type": "CDS", "name": "PAU8", "start": 1807, "stop": 2169, "strand": -1,
             "source": "PROTEIN_CODING", "contig": "NC_001133.9", "legend": "CDS - REV", "meta": {"Gene ID": "851229"}},
            {"type": "CDS", "name": "CDC19", "start": 71786, "stop": 73288, "strand": 1,
             "source": "PROTEIN_CODING", "contig": "NC_001133.9", "legend": "CDS - FWD", "meta": {"Gene ID": "851193"}},
            {"type": "tRNA", "name": "tP(UGG)A", "start": 139152, "stop": 139254, "strand": 1,
             "source": "SMALL_RNA", "contig": "NC_001133.9", "legend": "tRNA", "meta": {"Gene ID": "851262"}},
        ],
        "plots": [
            {"name": "gc-content", "source": "gc-content", "positions": [1], "scores": [0.38], "legend": "GC Content"},
            {"name": "gc-skew", "source": "gc-skew", "positions": [1], "scores": [0.0],
             "legendPositive": "GC Skew+", "legendNegative": "GC Skew-"},
        ],
        "legend": {"position": "bottom-right", "items": [
            {"name": "CDS - REV", "swatchColor": "rgba(252,52,101,1)"},
            {"name": "CDS - FWD", "swatchColor": "rgba(101,52,252,1)"},
            {"name": "tRNA", "swatchColor": "rgba(153,0,153,0.5)"},
            {"name": "GC Content", "swatchColor": "rgba(0,0,0,1)"},
            {"name": "GC Skew+", "swatchColor": "rgba(0,153,0,1)"},
            {"name": "GC Skew-", "swatchColor": "rgba(153,0,153,1)"},
        ]},
        "tracks": [
            {"name": "Protein-Coding Genes", "separateFeaturesBy": "strand", "dataType": "feature",
             "dataMethod": "source", "dataKeys": "PROTEIN_CODING"},
            {"name": "GC Content", "thicknessRatio": 2, "dataType": "plot", "dataMethod": "source", "dataKeys": "gc-content"},
            {"name": "GC Skew", "thicknessRatio": 2, "dataType": "plot", "dataMethod": "source", "dataKeys": "gc-skew"},
        ],
    }}


def test_tidy_drops_gc_skew_and_names_protein_coding_by_strand():
    doc = stored_map()
    summary = tidy_map(doc)
    root = doc["cgview"]

    assert summary["changed"] is True
    assert (summary["plots_removed"], summary["tracks_removed"], summary["features_relabelled"]) == (1, 1, 2)
    assert [p["name"] for p in root["plots"]] == ["gc-content"]
    assert [t["name"] for t in root["tracks"]] == ["Protein-Coding Genes", "GC Content"]
    by_name = {f["name"]: f for f in root["features"]}
    assert (by_name["PAU8"]["strand"], by_name["PAU8"]["legend"]) == (-1, "Protein-coding (− strand)")
    assert (by_name["CDC19"]["strand"], by_name["CDC19"]["legend"]) == (1, "Protein-coding (+ strand)")
    assert root["tracks"][0]["separateFeaturesBy"] == "strand"

    items = {i["name"]: i["swatchColor"] for i in root["legend"]["items"]}
    # The strand entries are drawn in the old entries' colours.
    assert items == {"Protein-coding (− strand)": "rgba(252,52,101,1)",
                     "Protein-coding (+ strand)": "rgba(101,52,252,1)",
                     "tRNA": "rgba(153,0,153,0.5)", "GC Content": "rgba(0,0,0,1)"}
    assert summary["legend_recoloured"] == 0
    assert summary["legend_before"] == ["CDS - REV", "CDS - FWD", "tRNA", "GC Content", "GC Skew+", "GC Skew-"]
    # + before −, whichever strand the first gene on the map happened to be on.
    assert summary["legend_after"] == ["Protein-coding (+ strand)", "Protein-coding (− strand)", "tRNA", "GC Content"]
    # Everything else is untouched.
    assert root["legend"]["position"] == "bottom-right"
    assert root["sequence"] == stored_map()["cgview"]["sequence"]


def test_a_tidy_map_is_left_alone():
    doc = stored_map()
    tidy_map(doc)
    snapshot = copy.deepcopy(doc)

    again = tidy_map(doc)

    assert again["changed"] is False
    assert (again["plots_removed"], again["tracks_removed"], again["features_relabelled"]) == (0, 0, 0)
    assert doc == snapshot


def test_every_map_gets_the_same_legend_colours_and_order():
    # The old builder dealt colours out in the order families turned up: on
    # this map tRNA has Small RNA's green and rRNA Pseudogene's orange, and the
    # legend starts with whatever came first.
    doc = stored_map()
    root = doc["cgview"]
    for legend, source, name in [("Pseudogene", "PSEUDOGENE", "PSG1"), ("Small RNA", "SMALL_RNA", "SNR17A"),
                                 ("rRNA", "SMALL_RNA", "RDN5-1"), ("Pathogenic", "VARIANTS", "glyph")]:
        root["features"].append({"type": "gene", "name": name, "start": 10, "stop": 20, "strand": 1,
                                 "source": source, "contig": "NC_001133.9", "legend": legend, "meta": {}})
    root["legend"]["items"] = [
        {"name": "Pseudogene", "swatchColor": "rgba(255,165,0,0.5)"},
        {"name": "CDS - REV", "swatchColor": "rgba(252,52,101,1)"},
        {"name": "tRNA", "swatchColor": "rgba(0,153,53,0.5)"},
        {"name": "Small RNA", "swatchColor": "rgba(0,153,53,0.5)"},
        {"name": "rRNA", "swatchColor": "rgba(255,165,0,0.5)"},
        {"name": "CDS - FWD", "swatchColor": "rgba(101,52,252,1)"},
        {"name": "Pathogenic", "swatchColor": "rgba(185,28,28,1)"},
        {"name": "GC Content", "swatchColor": "rgba(0,0,0,1)"},
    ]

    summary = tidy_map(doc)

    assert summary["changed"] is True
    assert summary["legend_recoloured"] == 2
    assert [(i["name"], i["swatchColor"]) for i in root["legend"]["items"]] == [
        ("Protein-coding (+ strand)", "rgba(101,52,252,1)"),
        ("Protein-coding (− strand)", "rgba(252,52,101,1)"),
        ("Small RNA", "rgba(0,153,53,0.5)"),
        ("tRNA", "rgba(153,0,153,0.5)"),
        ("rRNA", "rgba(75,123,153,0.5)"),
        ("Pseudogene", "rgba(255,165,0,0.5)"),
        # Another source's entry keeps its colour and follows the gene entries.
        ("Pathogenic", "rgba(185,28,28,1)"),
        ("GC Content", "rgba(0,0,0,1)"),
    ]
    assert tidy_map(doc)["changed"] is False


def test_entries_built_in_the_fallback_grey_get_their_colours():
    # Pigeon pea and wild emmer wheat were built from the empty template on
    # 2 October, before the table listed the strand entries or GC Content.
    doc = stored_map()
    tidy_map(doc)
    for item in doc["cgview"]["legend"]["items"]:
        if item["name"] != "tRNA":
            item["swatchColor"] = GREY

    summary = tidy_map(doc)

    assert summary["changed"] is True and summary["legend_recoloured"] == 3
    assert {i["name"]: i["swatchColor"] for i in doc["cgview"]["legend"]["items"]} == {
        "Protein-coding (+ strand)": "rgba(101,52,252,1)", "Protein-coding (− strand)": "rgba(252,52,101,1)",
        "tRNA": "rgba(153,0,153,0.5)", "GC Content": "rgba(0,0,0,1)"}


def test_a_new_build_takes_every_colour_from_the_table():
    # The reference build starts from the template's empty legend, adds the GC
    # content plot (DatasetService.getChromosomeData), then the gene layer.
    doc = getTemplate("GCF_000000000.1")
    doc["cgview"]["plots"] = [{"name": "gc-content", "source": "gc-content", "positions": [1], "scores": [0.4],
                               "legend": "GC Content"}]
    loci = [{"chromosome_accession": "NC_1.1", "start": 100 * i + 1, "stop": 100 * i + 90, "ncbi_gene_id": str(i),
             "biotype_family": family, "biotype": biotype, "orientation": orientation}
            for i, (family, biotype, orientation) in enumerate([
                ("PSEUDOGENE", "pseudogene", "plus"), ("PROTEIN_CODING", "protein_coding", "minus"),
                ("SMALL_RNA", "tRNA", "plus"), ("PROTEIN_CODING", "protein_coding", "plus")])]

    replace_gene_features(doc, [feature_for_locus(locus) for locus in loci])

    assert [(i["name"], i["swatchColor"]) for i in doc["cgview"]["legend"]["items"]] == [
        ("Protein-coding (+ strand)", "rgba(101,52,252,1)"),
        ("Protein-coding (− strand)", "rgba(252,52,101,1)"),
        ("tRNA", "rgba(153,0,153,0.5)"),
        ("Pseudogene", "rgba(255,165,0,0.5)"),
        ("GC Content", "rgba(0,0,0,1)"),
    ]


def test_a_document_that_is_not_a_map_is_refused():
    with pytest.raises(ValueError, match="not a CGView document"):
        tidy_map({"features": []})


def test_new_builds_start_without_a_gc_skew_track():
    tracks = getTemplate("GCF_000000000.1")["cgview"]["tracks"]
    assert "GC Skew" not in [t["name"] for t in tracks]
    assert not any(t.get("dataKeys") == "gc-skew" for t in tracks)


# --- The pipeline, against a map on disk -------------------------------------

@pytest.fixture
def data_dir(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "data_dir", tmp_path)
    monkeypatch.setattr(settings, "genomes_dir", tmp_path / "genomes")
    return tmp_path


def write_map(path, doc):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", encoding="utf-8") as f:
        json.dump(doc, f)


def read_map(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def request(path):
    return TidyMapRequest(job_id="test", accession="GCF_000146045.2", cgview_json_path=str(path))


def test_the_pass_rewrites_a_stored_map_once(data_dir):
    path = data_dir / "genomes" / "fungi" / "GCF_000146045.2" / "cgview.json.gz"
    write_map(path, stored_map())

    first = tidy_pipeline.run(request(path))
    assert first.success and first.changed
    assert (first.plots_removed, first.tracks_removed, first.features_relabelled) == (1, 1, 2)
    assert first.legend_recoloured == 0
    tidied = read_map(path)
    assert [p["name"] for p in tidied["cgview"]["plots"]] == ["gc-content"]
    assert not list(path.parent.glob("*.tmp"))

    # A rerun reads the map, finds nothing to do and leaves the file alone.
    stamp = path.stat().st_mtime_ns
    second = tidy_pipeline.run(request(path))
    assert second.success and not second.changed
    assert path.stat().st_mtime_ns == stamp


def test_the_older_data_root_is_accepted(data_dir):
    # 60 failed and reference genomes keep maps under euglid-data/genomes/.
    path = data_dir / "euglid-data" / "genomes" / "insects" / "GCF_000002335.3" / "cgview.json.gz"
    write_map(path, stored_map())
    assert tidy_pipeline.run(request(path)).changed


def test_a_missing_map_is_reported_as_missing_not_failed(data_dir):
    result = tidy_pipeline.run(request(data_dir / "genomes" / "x" / "GCF_1" / "cgview.json.gz"))
    assert not result.success and result.missing


@pytest.mark.parametrize("name", ["genome.sig", "cgview.json.gz.bak"])
def test_only_a_map_file_is_rewritten(data_dir, name):
    path = data_dir / "genomes" / "fungi" / "GCF_000146045.2" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"not a map")
    result = tidy_pipeline.run(request(path))
    assert not result.success and not result.missing
    assert "not a cgview.json map" in result.error
    assert path.read_bytes() == b"not a map"


def test_a_path_outside_shared_storage_is_refused(data_dir, tmp_path_factory):
    elsewhere = tmp_path_factory.mktemp("elsewhere") / "cgview.json.gz"
    write_map(elsewhere, stored_map())
    result = tidy_pipeline.run(request(elsewhere))
    assert not result.success and "not under shared data storage" in result.error
    assert read_map(elsewhere) == stored_map()
