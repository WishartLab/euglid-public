"""The gene table builder: primary contigs only, and which previous rows it keeps.

The rule it implements came out of the 2026-11-04 refresh: 17 genes (ABO, ORAI1,
IFNL4, ...) would have lost their coding annotation because NCBI annotates the
coding transcript only on a patch where GRCh38's primary sequence is wrong or
null. Each case below is one of the kinds that refresh had to tell apart.
"""
import json
from datetime import datetime, timezone

from scripts import build_gene_table as gt


def row(name, chrom, start, end, cds=None, gene=None, strand="+"):
    cds_start, cds_end = cds if cds else (end, end)
    return "\t".join(map(str, [
        0, name, chrom, strand, start, end, cds_start, cds_end, 1, f"{start},", f"{end},", 0,
        gene or name, "cmpl", "cmpl", "0,",
    ])) + "\n"


SOURCE = [
    # ordinary gene, on the primary contig in both
    row("NM_000001.2", "chr1", 1000, 2000, (1100, 1900), "KEEP"),
    # NCBI moved the coding transcript to a fix patch; primary has a non-coding record
    row("NM_000002.4", "chr9_KN196479v1_fix", 50, 900, (60, 800), "NULLREF"),
    row("NR_000002.1", "chr9", 5000, 6000, None, "NULLREF"),
    # coding transcript on an alt; the primary locus belongs to a paralog
    row("NM_000003.3", "chr19_KI270890v1_alt", 10, 500, (20, 400), "PARALOG_B"),
    row("NM_000004.1", "chr19", 7000, 8000, (7100, 7900), "PARALOG_A"),
    # an alt-contig copy of an ordinary gene, dropped like any other off-primary row
    row("NM_000001.2", "chr1_KI270706v1_random", 10, 200, (20, 190), "KEEP"),
]

PREVIOUS = [
    row("NM_000001.1", "chr1", 1000, 2000, (1100, 1900), "KEEP"),
    row("NM_000002.3", "chr9", 5000, 6000, (5100, 5900), "NULLREF"),
    row("NM_000003.2", "chr19", 7000, 8000, (7100, 7900), "PARALOG_B"),
    # retired: NCBI no longer has the accession anywhere
    row("NM_000005.1", "chr2", 3000, 4000, (3100, 3900), "RETIRED"),
]


def build(tmp_path):
    source = tmp_path / "ncbiRefSeqCurated.txt"
    previous = tmp_path / "old.txt"
    source.write_text("".join(SOURCE))
    previous.write_text("".join(PREVIOUS))
    manifest = gt.build(source, previous, tmp_path / "out",
                        datetime(2025, 8, 13, 15, 30, 40, tzinfo=timezone.utc))
    table = (tmp_path / "out" / gt.TABLE).read_text().splitlines(keepends=True)
    return manifest, table


def test_keeps_primary_contig_rows_as_they_are(tmp_path):
    _, table = build(tmp_path)

    assert table[:3] == [SOURCE[0], SOURCE[2], SOURCE[4]]
    assert not any("_fix" in l or "_alt" in l or "_random" in l for l in table)


def test_restores_only_the_gene_ncbi_annotates_as_coding_only_on_a_patch(tmp_path):
    manifest, table = build(tmp_path)

    assert table[3:] == [PREVIOUS[1]]
    assert manifest["restored_from_previous"] == [
        {"gene": "NULLREF", "transcript": "NM_000002.3", "locus": "chr9:5000-6000"},
    ]


def test_counts_what_it_dropped_and_dates_the_source(tmp_path):
    manifest, _ = build(tmp_path)

    assert manifest["source_rows"] == 6
    assert manifest["dropped_off_primary"] == 3
    assert manifest["rows"] == 4
    assert manifest["source_date"] == "2025-08-13T15:30:40+00:00"
    json.dumps(manifest)
