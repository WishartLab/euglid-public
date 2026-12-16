"""Gene *loci* — the unit NCBI counts and the map should draw.

Until now the map's gene features came from NCBI's product report, which only
answers for a locus with a RefSeq product. Measured on production 2026-09-18:

    yeast GCF_000146045.2   genes rows 6,157   NCBI annotation count 6,477
                            (all 299 tRNA loci and all 18 pseudogenes missing)
    human GCF_000001405.40  pseudogene rows 1,204   NCBI count 17,070

The GFF3 gene/pseudogene rows are the authority — for yeast they reproduce
NCBI's 6,021 protein-coding + 438 non-coding + 18 pseudogene exactly — so the
walk reports one record per locus, and the map's gene layer is rebuilt from the
gene records made of them (services/gene_records.py).
"""
from __future__ import annotations

import gzip
import json
import textwrap

import pytest

from services.GFF3GeneStructures import (
    ParseStats,
    biotype_family,
    iter_gene_structures,
    _xrefs_from_dbxref,
)
from services.cgview_gene_features import (
    GENE_TRACKS,
    feature_for_locus,
    feature_for_record,
    legend_for,
    replace_gene_features,
)


def write_gff(tmp_path, body: str, name: str = "genomic.gff") -> str:
    path = tmp_path / name
    path.write_text("##gff-version 3\n" + textwrap.dedent(body).lstrip())
    return str(path)


def collect_loci(path, **kwargs):
    """Drive the parse for its loci; the transcript records are drained too."""
    stats = ParseStats()
    loci: list[dict] = []
    records = [rec for rec, _ in iter_gene_structures(
        path, stats=stats, gene_cb=loci.append, **kwargs
    )]
    return loci, records, stats


# A protein-coding gene with structure, a tRNA (exon only, no CDS), a
# pseudogene, an lncRNA, and a gene whose only child is a regulatory feature
# with no structure at all. The last two are what the product-report join lost.
MIXED = """
    NC_1.1\tRefSeq\tgene\t100\t400\t.\t+\t.\tID=gene-A;Dbxref=GeneID:111,SGD:S000001;gene=AAA;locus_tag=YAL001C;gene_biotype=protein_coding
    NC_1.1\tRefSeq\tmRNA\t100\t400\t.\t+\t.\tID=rna-A;Parent=gene-A;transcript_id=NM_1.1;product=Protein A
    NC_1.1\tRefSeq\texon\t100\t400\t.\t+\t.\tID=exon-A;Parent=rna-A
    NC_1.1\tRefSeq\tCDS\t150\t350\t.\t+\t0\tID=cds-A;Parent=rna-A;protein_id=NP_1.1
    NC_1.1\tRefSeq\tgene\t500\t572\t.\t-\t.\tID=gene-T;Dbxref=GeneID:222;gene=tT(AGU)A;gene_biotype=tRNA
    NC_1.1\tRefSeq\ttRNA\t500\t572\t.\t-\t.\tID=rna-T;Parent=gene-T;product=tRNA-Thr
    NC_1.1\tRefSeq\texon\t500\t572\t.\t-\t.\tID=exon-T;Parent=rna-T
    NC_1.1\tRefSeq\tpseudogene\t800\t900\t.\t+\t.\tID=gene-P;Dbxref=GeneID:333;gene=YAL065C;gene_biotype=pseudogene;pseudo=true
    NC_1.1\tRefSeq\texon\t800\t900\t.\t+\t.\tID=exon-P;Parent=gene-P
    NC_1.1\tRefSeq\tgene\t1000\t2000\t.\t+\t.\tID=gene-L;Dbxref=GeneID:444;gene=LNC1;gene_biotype=lncRNA
    NC_1.1\tRefSeq\tlnc_RNA\t1000\t2000\t.\t+\t.\tID=rna-L;Parent=gene-L;transcript_id=NR_1.1
    NC_1.1\tRefSeq\texon\t1000\t2000\t.\t+\t.\tID=exon-L;Parent=rna-L
    NC_1.1\tRefSeq\tgene\t3000\t3100\t.\t+\t.\tID=gene-E;Dbxref=GeneID:555;gene=IGH;gene_biotype=C_region
    NC_1.1\tRefSeq\tenhancer\t3000\t3100\t.\t+\t.\tID=enh-E;Parent=gene-E
"""


def test_every_locus_is_reported_including_those_with_no_structure(tmp_path):
    loci, records, stats = collect_loci(write_gff(tmp_path, MIXED))

    assert [l["ncbi_gene_id"] for l in loci] == ["111", "222", "333", "444", "555"]
    assert stats.gene_loci == 5
    assert stats.genes == 5
    # gene-E's only child is an enhancer: no structure, so no transcript row —
    # but it is a real locus and NCBI counts it.
    assert stats.structureless_rows == 1
    assert {r["ncbi_gene_id"] for r in records} == {"111", "222", "333", "444"}

    by_id = {l["ncbi_gene_id"]: l for l in loci}
    assert by_id["555"]["transcript_count"] == 1
    assert by_id["555"]["transcript_accession"] is None  # nothing structured to name


def test_a_locus_carries_what_the_gene_row_and_the_card_need(tmp_path):
    loci, _, _ = collect_loci(write_gff(tmp_path, MIXED))
    a, t, p = loci[0], loci[1], loci[2]

    assert a == {
        "chromosome_accession": "NC_1.1", "gene_gff_id": "gene-A", "ncbi_gene_id": "111",
        "symbol": "AAA", "name": None, "locus_tag": "YAL001C",
        "biotype": "protein_coding", "biotype_family": "PROTEIN_CODING",
        "start": 100, "stop": 400, "orientation": "plus",
        "pseudo": False, "partial": False, "description": None, "synonyms": [],
        "xrefs": {"GeneID": "111", "SGD": "S000001"},
        "transcript_count": 1, "transcript_accession": "NM_1.1",
        "protein_accession": "NP_1.1", "product": "Protein A", "feature_type": "mRNA",
    }
    assert (t["biotype"], t["biotype_family"], t["orientation"]) == ("tRNA", "SMALL_RNA", "minus")
    assert t["product"] == "tRNA-Thr"
    assert (p["biotype_family"], p["pseudo"]) == ("PSEUDOGENE", True)


def test_loci_on_a_filtered_contig_are_not_reported(tmp_path):
    # dedent first: the appended line has no indent, so a common prefix would
    # not be found and every seqid would keep four leading spaces.
    extra = textwrap.dedent(MIXED).lstrip() + (
        "NW_scaffold.1\tRefSeq\tgene\t1\t50\t.\t+\t.\tID=gene-S;Dbxref=GeneID:999;gene_biotype=protein_coding\n"
    )
    loci, _, stats = collect_loci(write_gff(tmp_path, extra), valid_seqids=["NC_1.1"])

    assert "999" not in {l["ncbi_gene_id"] for l in loci}
    assert stats.gene_loci == 5
    assert stats.unknown_seqids == {"NW_scaffold.1": 1}


def test_dbxref_keeps_every_database_the_card_links_to():
    human = _xrefs_from_dbxref("GeneID:672,HGNC:HGNC:1100,MIM:113705,Ensembl:ENSG00000012048")
    assert human["GeneID"] == "672"
    assert human["HGNC"] == "HGNC:1100"   # NCBI writes the prefix twice; kept verbatim
    assert human["Ensembl"] == "ENSG00000012048"
    assert _xrefs_from_dbxref("GeneID:851203,SGD:S000002365")["SGD"] == "S000002365"
    assert _xrefs_from_dbxref("") == {}
    assert _xrefs_from_dbxref("nonsense,GeneID:,GeneID:7") == {"GeneID": "7"}


@pytest.mark.parametrize("biotype,family", [
    ("protein_coding", "PROTEIN_CODING"), ("lncRNA", "LNCRNA"), ("tRNA", "SMALL_RNA"),
    ("rRNA", "SMALL_RNA"), ("piRNA", "SMALL_RNA"), ("pseudogene", "PSEUDOGENE"),
    ("transcribed_pseudogene", "PSEUDOGENE"), ("V_segment_pseudogene", "PSEUDOGENE"),
    ("tRNA_pseudogene", "PSEUDOGENE"), ("V_segment", "IG_TCR"), ("C_region", "IG_TCR"),
    ("ncRNA", "OTHER_RNA"), ("misc_RNA", "OTHER_RNA"), ("other", "OTHER_RNA"),
    ("a_biotype_from_a_future_release", "OTHER_RNA"), (None, "OTHER_RNA"),
])
def test_biotype_families_cover_the_observed_vocabulary(biotype, family):
    assert biotype_family(biotype) == family


# ---------------------------------------------------------------------------
# The map's gene layer
# ---------------------------------------------------------------------------

def existing_map():
    """A map as the reference build leaves it: protein-coding features with
    UniProt/GO metadata, a thin non-coding layer, the GC plots."""
    return {"cgview": {
        "version": "1.1.0",
        "sequence": {"contigs": [{"id": "NC_1.1", "name": "NC_1.1", "length": 5000}]},
        "features": [
            {"type": "CDS", "name": "Protein A", "start": 100, "stop": 400, "strand": 1,
             "source": "PROTEIN_CODING", "contig": "NC_1.1", "legend": "CDS - FWD",
             "meta": {"Gene ID": "111", "UniProt Accession": "P41058",
                      "go_molecular_functions": ["GO:1"]}},
            {"type": "ncRNA", "name": "old-nc", "start": 1000, "stop": 2000, "strand": 1,
             "source": "NON_PROTEIN_CODING", "contig": "NC_1.1", "legend": "ncRNA", "meta": {}},
            {"type": "variant", "name": "glyph", "start": 10, "stop": 10, "strand": 1,
             "source": "VARIANTS", "contig": "NC_1.1", "legend": "Pathogenic", "meta": {}},
        ],
        "plots": [{"name": "gc-content", "source": "gc-content", "positions": [1], "scores": [0.4],
                   "legend": "GC Content"},
                  {"name": "gc-skew", "source": "gc-skew", "positions": [1], "scores": [0.0],
                   "legendPositive": "GC Skew+", "legendNegative": "GC Skew-"}],
        "legend": {"position": "bottom-right", "items": [
            {"name": "CDS - FWD", "swatchColor": "rgba(101,52,252,1)"},
            {"name": "ncRNA", "swatchColor": "rgba(0,0,153,0.5)"},
            {"name": "GC Content", "swatchColor": "rgba(0,0,0,1)"},
            {"name": "GC Skew+", "swatchColor": "rgba(0,153,0,1)"},
            {"name": "GC Skew-", "swatchColor": "rgba(153,0,153,1)"},
        ]},
        "tracks": [
            {"name": "Protein-Coding Genes", "dataMethod": "source", "dataKeys": "PROTEIN_CODING"},
            {"name": "Non-Protein-Coding Genes", "dataMethod": "source", "dataKeys": "NON_PROTEIN_CODING"},
            {"name": "GC Content", "dataType": "plot", "dataMethod": "source", "dataKeys": "gc-content"},
            {"name": "GC Skew", "dataType": "plot", "dataMethod": "source", "dataKeys": "gc-skew"},
        ],
    }}


def features_from(loci, uniprot=None):
    """Map features the way the gene-record pass builds them: one record per
    locus, carrying the UniProt join when there was one."""
    uniprot = uniprot or {}
    records = [
        {**locus, "gene_id": locus["ncbi_gene_id"], "uniprot_accession": uniprot.get(locus["ncbi_gene_id"])}
        for locus in loci
    ]
    return [f for f in (feature_for_record(r) for r in records) if f]


def test_replace_rebuilds_every_family_protein_coding_included(tmp_path):
    loci, _, _ = collect_loci(write_gff(tmp_path, MIXED))
    doc = existing_map()

    summary = replace_gene_features(doc, features_from(loci, uniprot={"111": "P41058"}))
    features = doc["cgview"]["features"]

    # The product-report feature is replaced by one built from the same record
    # as the gene row: its UniProt accession comes from the record, and no GO
    # lists ride along in the map (the card reads them from the row).
    pc = [f for f in features if f["source"] == "PROTEIN_CODING"]
    assert len(pc) == 1
    assert pc[0]["meta"]["Gene ID"] == "111"
    assert pc[0]["meta"]["UniProt Accession"] == "P41058"
    assert "go_molecular_functions" not in pc[0]["meta"]

    assert "NON_PROTEIN_CODING" not in {f["source"] for f in features}
    assert {f["source"] for f in features if f["source"] != "VARIANTS"} == {
        "PROTEIN_CODING", "SMALL_RNA", "PSEUDOGENE", "LNCRNA", "IG_TCR"
    }
    # A feature this module does not own is left alone.
    assert any(f["source"] == "VARIANTS" for f in features)

    assert summary["by_family"] == {
        "PROTEIN_CODING": 1, "LNCRNA": 1, "SMALL_RNA": 1, "PSEUDOGENE": 1, "IG_TCR": 1
    }
    assert summary["features_before"] == 3
    assert summary["features_after"] == 6


def test_a_record_without_uniprot_has_no_uniprot_meta(tmp_path):
    loci, _, _ = collect_loci(write_gff(tmp_path, MIXED))
    feature = next(f for f in features_from(loci) if f["source"] == "PROTEIN_CODING")
    assert "UniProt Accession" not in feature["meta"]
    assert feature["legend"] == "Protein-coding (+ strand)"


def test_rewritten_features_stay_clickable_and_labelled(tmp_path):
    loci, _, _ = collect_loci(write_gff(tmp_path, MIXED))
    trna = feature_for_locus(next(l for l in loci if l["biotype"] == "tRNA"))

    # `Gene ID` in meta is what a click sends to GET /api/geneAnnotation.
    assert trna["meta"]["Gene ID"] == "222"
    assert trna["name"] == "tT(AGU)A"
    assert trna["strand"] == -1
    assert trna["contig"] == "NC_1.1"
    assert trna["legend"] == "tRNA"
    assert trna["source"] == "SMALL_RNA"

    # A locus with no symbol still gets a name and is drawn.
    bare = feature_for_locus({"chromosome_accession": "NC_1.1", "start": 1, "stop": 2,
                              "biotype_family": "OTHER_RNA", "ncbi_gene_id": "9"})
    assert bare["name"] == "9"
    # A locus with no coordinates cannot be drawn at all.
    assert feature_for_locus({"chromosome_accession": "NC_1.1", "biotype_family": "OTHER_RNA"}) is None


def test_legend_is_by_family_with_rrna_and_trna_kept_apart():
    # Gene loci, not CDSs, told apart by strand in NCBI's terms.
    assert legend_for("protein_coding", "PROTEIN_CODING", "plus") == "Protein-coding (+ strand)"
    assert legend_for("protein_coding", "PROTEIN_CODING", "minus") == "Protein-coding (− strand)"
    assert legend_for("tRNA", "SMALL_RNA", "plus") == "tRNA"
    assert legend_for("rRNA", "SMALL_RNA", "plus") == "rRNA"
    assert legend_for("snoRNA", "SMALL_RNA", "plus") == "Small RNA"
    assert legend_for("lncRNA", "LNCRNA", "plus") == "lncRNA"
    assert legend_for("pseudogene", "PSEUDOGENE", "plus") == "Pseudogene"
    assert legend_for("V_segment", "IG_TCR", "plus") == "IG/TCR segment"


def test_tracks_and_legend_are_merged_not_clobbered(tmp_path):
    loci, _, _ = collect_loci(write_gff(tmp_path, MIXED))
    doc = existing_map()

    replace_gene_features(doc, features_from(loci))

    names = [t["name"] for t in doc["cgview"]["tracks"]]
    # The GC skew track goes with its plot: a eukaryote map does not draw skew.
    assert names == ["Protein-Coding Genes", "Non-Coding Genes", "Pseudogenes", "GC Content"]
    assert "Non-Protein-Coding Genes" not in names
    non_coding = next(t for t in doc["cgview"]["tracks"] if t["name"] == "Non-Coding Genes")
    assert non_coding["dataKeys"] == ["LNCRNA", "SMALL_RNA", "OTHER_RNA", "IG_TCR"]

    items = {i["name"]: i["swatchColor"] for i in doc["cgview"]["legend"]["items"]}
    # Every legend value in use has an item, in the colour and order every map
    # shares; the variant glyphs' entry, which no gene pass owns, follows them.
    assert list(items) == ["Protein-coding (+ strand)", "lncRNA", "tRNA", "IG/TCR segment", "Pseudogene",
                           "Pathogenic", "GC Content"]
    assert items["Protein-coding (+ strand)"] == "rgba(101,52,252,1)"
    assert "CDS - FWD" not in items and "CDS - REV" not in items
    for value in {f["legend"] for f in doc["cgview"]["features"]}:
        assert value in items, value
    # The GC content legend survives even though no feature refers to it; the
    # skew plot and its legend are gone.
    assert items["GC Content"] == "rgba(0,0,0,1)"
    assert "GC Skew+" not in items and "GC Skew-" not in items
    assert [p["name"] for p in doc["cgview"]["plots"]] == ["gc-content"]
    # The superseded vocabulary is dropped rather than left beside the family
    # names that replace it.
    assert "ncRNA" not in items
    assert doc["cgview"]["legend"]["position"] == "bottom-right"
    # Untouched sections survive.
    assert doc["cgview"]["plots"][0]["name"] == "gc-content"
    assert doc["cgview"]["sequence"]["contigs"][0]["id"] == "NC_1.1"


def test_replacing_twice_gives_the_same_map(tmp_path):
    loci, _, _ = collect_loci(write_gff(tmp_path, MIXED))
    doc = existing_map()

    first = replace_gene_features(doc, features_from(loci))
    snapshot = json.dumps(doc, sort_keys=True)
    second = replace_gene_features(doc, features_from(loci))

    assert json.dumps(doc, sort_keys=True) == snapshot
    # `features_before` and `plots_removed` measure the input, so they
    # legitimately change once the first replace has run (it retired the skew
    # plot); everything it produced is identical.
    measured = {"features_before", "plots_removed"}
    assert {k: v for k, v in first.items() if k not in measured} == \
           {k: v for k, v in second.items() if k not in measured}
    assert second["features_before"] == first["features_after"]
    assert (first["plots_removed"], second["plots_removed"]) == (1, 0)


def test_a_document_that_is_not_a_map_is_refused():
    with pytest.raises(ValueError, match="not a CGView document"):
        replace_gene_features({"features": []}, [])
