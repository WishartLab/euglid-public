"""Gene records: one row per locus, every field from one transcript.

The records replace rows built from the first transcript of NCBI's product
report, which on production described a non-representative isoform for 43% of
human coding genes and joined UniProt for 0.4% of coding genes collection-wide.
These tests pin the rules: the representative transcript supplies accessions
and sequences, UniProt joins in a fixed order and keeps positions only for its
canonical isoform, domains come from InterPro matches on the protein itself,
and GO falls back from UniProt to NCBI to InterPro2GO.
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import pytest

from services.gene_records import (
    GeneRecordBuilder,
    UniProtIndex,
    interpro_domains,
    iter_gene_records,
    merge_domains,
    report_xrefs,
    walk_annotation,
)
from tools import UniParcService, UniProtService
from tools.UniParcService import parse_go_obo, parse_interpro2go, sequence_key

FIXTURES = Path(__file__).parent / "fixtures"

PROTEIN_1 = "MSTNPKPQRKTKRNTNRRPQDVKFPGG*"   # representative isoform of gene 101
PROTEIN_2 = "MSTNPKPQRKTKRNTNRRPQDVKF*"      # the other isoform
PROTEIN_X = "MKKLLPTAAAGLLLLAAQPAMA*"        # pseudoautosomal gene, both copies
MRNA_1 = "ATGAGCACGAATCCTAAACCTCAAAGAAAAACCAAACGTAACACCAACCGTCGCCCACAGGACGTCAAGTTCCCGGGCGGTTGA"

GFF = """\
NC_1.1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-ABC1;Dbxref=GeneID:101,HGNC:HGNC:1;Name=ABC1;gene=ABC1;gene_biotype=protein_coding;description=ABC transporter 1
NC_1.1\tRefSeq\tmRNA\t100\t900\t.\t+\t.\tID=rna-NM_1.1;Parent=gene-ABC1;transcript_id=NM_1.1;tag=MANE Select;product=ABC transporter 1 isoform a
NC_1.1\tRefSeq\texon\t100\t900\t.\t+\t.\tParent=rna-NM_1.1
NC_1.1\tRefSeq\tCDS\t100\t183\t.\t+\t0\tParent=rna-NM_1.1;protein_id=NP_1.1
NC_1.1\tRefSeq\tmRNA\t100\t800\t.\t+\t.\tID=rna-NM_2.1;Parent=gene-ABC1;transcript_id=NM_2.1;product=ABC transporter 1 isoform b
NC_1.1\tRefSeq\texon\t100\t800\t.\t+\t.\tParent=rna-NM_2.1
NC_1.1\tRefSeq\tCDS\t100\t174\t.\t+\t0\tParent=rna-NM_2.1;protein_id=NP_2.1
NC_1.1\tRefSeq\tgene\t2000\t2072\t.\t-\t.\tID=gene-TRNA1;Dbxref=GeneID:102;Name=TRNA1;gene=TRNA1;gene_biotype=tRNA
NC_1.1\tRefSeq\ttRNA\t2000\t2072\t.\t-\t.\tID=rna-TRNA1;Parent=gene-TRNA1;product=tRNA-Ala
NC_1.1\tRefSeq\texon\t2000\t2072\t.\t-\t.\tParent=rna-TRNA1
NC_1.1\tRefSeq\tgene\t3000\t3100\t.\t+\t.\tID=gene-NOID;Name=NOID;gene_biotype=lncRNA
NC_1.1\tRefSeq\tlnc_RNA\t3000\t3100\t.\t+\t.\tID=rna-NOID;Parent=gene-NOID
NC_1.1\tRefSeq\texon\t3000\t3100\t.\t+\t.\tParent=rna-NOID
NC_X.1\tRefSeq\tgene\t500\t600\t.\t+\t.\tID=gene-PAR1;Dbxref=GeneID:103;Name=PAR1;gene=PAR1;gene_biotype=protein_coding
NC_X.1\tRefSeq\tmRNA\t500\t600\t.\t+\t.\tID=rna-NM_3.1;Parent=gene-PAR1;transcript_id=NM_3.1
NC_X.1\tRefSeq\tCDS\t500\t568\t.\t+\t0\tParent=rna-NM_3.1;protein_id=NP_3.1
NC_Y.1\tRefSeq\tgene\t500\t600\t.\t+\t.\tID=gene-PAR1-2;Dbxref=GeneID:103;Name=PAR1;gene=PAR1;gene_biotype=protein_coding
NC_Y.1\tRefSeq\tmRNA\t500\t600\t.\t+\t.\tID=rna-NM_3.1-2;Parent=gene-PAR1-2;transcript_id=NM_3.1
NC_Y.1\tRefSeq\tCDS\t500\t568\t.\t+\t0\tParent=rna-NM_3.1-2;protein_id=NP_3.1
"""


class FastaIndex(dict):
    """What SeqIO.index offers the builder: `in` and `[acc].seq`."""

    class _Record:
        def __init__(self, seq):
            self.seq = seq

    def __init__(self, sequences):
        super().__init__({k: self._Record(v) for k, v in sequences.items()})


def uniprot_entry(accession, *, sequence, refseq=(), gene_ids=(), reviewed=True,
                  isoforms=None, canonical=None, domains=(), go=()):
    """A UniProtKB JSON entry with just the sections the builder reads."""
    crc, length = sequence_key(sequence)
    xrefs = [{"database": "RefSeq", "id": r, "properties": [],
              **({"isoformId": isoforms[r]} if isoforms and r in isoforms else {})} for r in refseq]
    xrefs += [{"database": "GeneID", "id": g, "properties": []} for g in gene_ids]
    xrefs += [{"database": "GO", "id": gid, "properties": [
        {"key": "GoTerm", "value": term}, {"key": "GoEvidenceType", "value": evidence}]}
        for gid, term, evidence in go]
    comments = []
    if canonical:
        comments.append({"commentType": "ALTERNATIVE PRODUCTS", "isoforms": [
            {"isoformIds": [canonical], "isoformSequenceStatus": "Displayed"}]})
    return {
        "entryType": "UniProtKB reviewed (Swiss-Prot)" if reviewed else "UniProtKB unreviewed (TrEMBL)",
        "primaryAccession": accession,
        "proteinDescription": {"recommendedName": {"fullName": {"value": f"Protein {accession}"}}},
        "sequence": {"value": sequence.rstrip("*"), "length": length, "crc64": crc},
        "comments": comments,
        "features": [{"type": "Domain", "description": name,
                      "location": {"start": {"value": s}, "end": {"value": e}}} for name, s, e in domains],
        "uniProtKBCrossReferences": xrefs,
    }


@pytest.fixture
def annotation(tmp_path):
    gff = tmp_path / "genomic.gff"
    gff.write_text("##gff-version 3\n" + GFF)
    transcripts = []
    loci, gene_proteins = walk_annotation(str(gff), valid_seqids=None, transcript_sink=transcripts.append)
    return loci, gene_proteins, transcripts


def build(loci, gene_proteins, **sources):
    builder = GeneRecordBuilder(
        rna=FastaIndex({"NM_1.1": MRNA_1}),
        protein=FastaIndex({"NP_1.1": PROTEIN_1, "NP_2.1": PROTEIN_2, "NP_3.1": PROTEIN_X}),
        **sources,
    )
    records = {(r["gene_id"], r["chromosome_accession"]): r for r in iter_gene_records(loci, gene_proteins, builder)}
    return records, builder.stats


def test_one_record_per_locus_with_a_gene_id(annotation):
    loci, gene_proteins, transcripts = annotation
    records, stats = build(loci, gene_proteins)

    # The PAR gene is two loci; the locus without a GeneID is counted, not stored.
    assert set(records) == {("101", "NC_1.1"), ("102", "NC_1.1"), ("103", "NC_X.1"), ("103", "NC_Y.1")}
    assert stats["skipped_no_gene_id"] == 1
    assert len(transcripts) == 6
    assert gene_proteins[("101", "NC_1.1")] == ["NP_1.1", "NP_2.1"]


def test_a_gene_annotated_in_two_parts_on_one_contig_is_one_locus(tmp_path):
    # Human GRCh38 chr22, GeneID 124905152: two GFF genes, the second "-2".
    # Two rows would collide on (genome, contig, GeneID) in one upsert batch.
    gff = tmp_path / "genomic.gff"
    gff.write_text("##gff-version 3\n" + "".join([
        "NC_22.1\tRefSeq\tgene\t15631953\t15674824\t.\t+\t.\tID=gene-LOC124905152;Dbxref=GeneID:124905152;Name=LOC124905152;pseudo=true;gene_biotype=pseudogene\n",
        "NC_22.1\tRefSeq\texon\t15631953\t15632100\t.\t+\t.\tParent=gene-LOC124905152\n",
        "NC_22.1\tRefSeq\tgene\t15634640\t15635313\t.\t+\t.\tID=gene-LOC124905152-2;Dbxref=GeneID:124905152;Name=LOC124905152;pseudo=true;gene_biotype=pseudogene\n",
        "NC_22.1\tRefSeq\texon\t15634640\t15635313\t.\t+\t.\tParent=gene-LOC124905152-2\n",
    ]) + GFF)
    loci, gene_proteins = walk_annotation(str(gff), valid_seqids=None, transcript_sink=lambda _r: None)
    parts = [l for l in loci if l["ncbi_gene_id"] == "124905152"]
    assert len(parts) == 1
    assert (parts[0]["gene_gff_id"], parts[0]["start"], parts[0]["stop"]) == ("gene-LOC124905152", 15631953, 15674824)
    records, _stats = build(loci, gene_proteins)
    assert ("124905152", "NC_22.1") in records
    # The same GeneID on two contigs (X and Y) is still two loci.
    assert {k for k in records if k[0] == "103"} == {("103", "NC_X.1"), ("103", "NC_Y.1")}


def test_every_field_comes_from_the_representative_transcript(annotation):
    loci, gene_proteins, _ = annotation
    records, _ = build(loci, gene_proteins)
    abc = records[("101", "NC_1.1")]

    # MANE Select wins over the longer-named or first-listed isoform.
    assert abc["transcript_accession"] == "NM_1.1"
    assert abc["protein_accession"] == "NP_1.1"
    assert abc["protein_sequence"] == PROTEIN_1
    assert abc["nucleotide_sequence"] == MRNA_1
    assert abc["molecular_weight"] == round(abc["molecular_weight"], 2) > 0
    assert abc["gene_type"] == "PROTEIN_CODING"
    assert abc["biotype_family"] == "PROTEIN_CODING"
    assert abc["name"] == "ABC transporter 1"
    assert abc["protein_name_full"] == "ABC transporter 1 isoform a"
    assert abc["xrefs"] == {"GeneID": "101", "HGNC": "HGNC:1"}

    trna = records[("102", "NC_1.1")]
    assert trna["protein_accession"] is None and trna["protein_sequence"] is None
    assert trna["gene_type"] == "tRNA"


def test_uniprot_joins_on_the_representative_protein_and_keeps_canonical_positions(annotation):
    loci, gene_proteins, _ = annotation
    entry = uniprot_entry("P11111", sequence=PROTEIN_1, refseq=["NP_1.1", "NP_2.1"],
                          isoforms={"NP_1.1": "P11111-1", "NP_2.1": "P11111-2"}, canonical="P11111-1",
                          domains=[("ABC 1", 2, 20)])
    records, stats = build(loci, gene_proteins, uniprot=UniProtIndex([entry]))
    abc = records[("101", "NC_1.1")]

    assert (abc["uniprot_accession"], abc["uniprot_match"], abc["uniprot_isoform"]) == ("P11111", "refseq", "P11111-1")
    assert abc["uniprot_reviewed"] is True
    assert abc["domains"] == [{"name": "ABC 1", "type": "Domain", "start": 2, "end": 20, "source": "UniProt"}]
    assert stats["uniprot_positions"] == 1


def test_positions_are_dropped_when_the_displayed_protein_is_another_isoform(annotation):
    loci, gene_proteins, _ = annotation
    # UniProt's canonical sequence is the *other* isoform; the representative
    # protein is only reachable through the gene's other RefSeq protein.
    entry = uniprot_entry("P22222", sequence=PROTEIN_2, refseq=["NP_2.1"],
                          isoforms={"NP_2.1": "P22222-1"}, canonical="P22222-1",
                          domains=[("ABC 1", 2, 20)], go=[("GO:0005524", "F:ATP binding", "IDA:UniProtKB")])
    records, stats = build(loci, gene_proteins, uniprot=UniProtIndex([entry]))
    abc = records[("101", "NC_1.1")]

    assert (abc["uniprot_accession"], abc["uniprot_match"], abc["uniprot_isoform"]) == ("P22222", "gene_protein", None)
    # Names and GO describe the gene; positions describe a sequence it isn't.
    assert abc["domains"] == []
    assert abc["go_molecular_functions"][0]["id"] == "GO:0005524"
    assert "uniprot_positions" not in stats


def test_join_steps_in_order_sequence_then_ncbi_link_then_gene_id(annotation):
    loci, gene_proteins, _ = annotation
    by_sequence = uniprot_entry("P33333", sequence=PROTEIN_1)
    records, _ = build(loci, gene_proteins, uniprot=UniProtIndex([by_sequence]))
    assert records[("101", "NC_1.1")]["uniprot_match"] == "sequence"
    assert records[("101", "NC_1.1")]["uniprot_isoform"] == "P33333"

    linked = uniprot_entry("P44444", sequence="MQQQ")
    records, _ = build(loci, gene_proteins, uniprot=UniProtIndex([linked]),
                       gene_reports={"101": {"swiss_prot_accessions": ["P44444"]}})
    assert records[("101", "NC_1.1")]["uniprot_match"] == "ncbi_link"

    by_gene = uniprot_entry("P55555", sequence="MQQQ", gene_ids=["103"])
    records, _ = build(loci, gene_proteins, uniprot=UniProtIndex([by_gene]))
    # Both pseudoautosomal loci reach the entry through their GeneID.
    assert records[("103", "NC_X.1")]["uniprot_match"] == "gene_id"
    assert records[("103", "NC_Y.1")]["uniprot_accession"] == "P55555"


def test_swiss_prot_wins_over_trembl_for_the_same_key(annotation):
    loci, gene_proteins, _ = annotation
    trembl = uniprot_entry("A0A000", sequence=PROTEIN_1, refseq=["NP_1.1"], reviewed=False)
    swiss = uniprot_entry("P66666", sequence="MQQQ", refseq=["NP_1.1"])
    records, stats = build(loci, gene_proteins, uniprot=UniProtIndex([trembl, swiss]))
    assert records[("101", "NC_1.1")]["uniprot_accession"] == "P66666"
    assert stats["uniprot_reviewed"] == 1


def test_go_falls_back_from_uniprot_to_ncbi_to_interpro(annotation):
    loci, gene_proteins, _ = annotation
    report = {"gene_ontology": {"molecular_functions": [
        {"go_id": "GO:0016887", "name": "ATP hydrolysis activity", "evidence_code": "IEA", "qualifier": "enables"},
        {"go_id": "GO:0003677", "name": "DNA binding", "evidence_code": "ND", "qualifier": "NOT enables"},
    ]}}
    matches = {sequence_key(PROTEIN_X): [
        {"db": "Pfam", "id": "PF00005", "interpro": "IPR003439", "name": "ABC transporter-like",
         "locations": [[3, 18]]}]}
    interpro2go = {"IPR003439": [{"id": "GO:0005524", "term": "ATP binding", "aspect": "F"}]}
    records, stats = build(loci, gene_proteins, gene_reports={"101": report},
                           uniparc=matches, interpro2go=interpro2go)

    ncbi = records[("101", "NC_1.1")]["go_molecular_functions"]
    assert ncbi == [{"id": "GO:0016887", "term": "ATP hydrolysis activity",
                     "evidence_code": "IEA", "assigned_by": "NCBI Gene"}]  # NOT row skipped
    interpro = records[("103", "NC_X.1")]["go_molecular_functions"]
    assert interpro == [{"id": "GO:0005524", "term": "ATP binding", "evidence_code": "IEA", "assigned_by": "InterPro"}]
    assert records[("103", "NC_X.1")]["interpro_ids"] == ["IPR003439"]
    assert records[("103", "NC_X.1")]["pfam_ids"] == ["PF00005"]
    assert stats["go_ncbi"] == 1 and stats["go_interpro"] == 2 and stats["interpro_matched"] == 2


def test_report_identifiers_fill_what_the_gff3_dbxref_lacks(annotation):
    loci, gene_proteins, _ = annotation
    reports = {
        # The GFF3 already names HGNC, so its value wins over the report's.
        "101": {"nomenclature_authority": {"authority": "HGNC", "identifier": "HGNC:999"},
                "ensembl_gene_ids": ["ENSG00000000101", "ENSG00000000999"],
                "gene_groups": [{"id": "23025", "method": "NCBI Ortholog"}]},
        # Yeast's case: an SGD ID on every report, on almost no GFF3 row.
        "102": {"nomenclature_authority": {"authority": "SGD", "identifier": "S000000102"}},
    }
    records, stats = build(loci, gene_proteins, gene_reports=reports)

    assert records[("101", "NC_1.1")]["xrefs"] == {
        "GeneID": "101", "HGNC": "HGNC:1", "Ensembl": "ENSG00000000101", "NCBI Ortholog": "101"}
    assert records[("102", "NC_1.1")]["xrefs"] == {"GeneID": "102", "SGD": "S000000102"}
    assert records[("103", "NC_X.1")]["xrefs"] == {"GeneID": "103"}
    assert stats["xrefs_from_report"] == 2


def test_report_xrefs_take_only_what_the_report_states():
    assert report_xrefs({}, "1") == {}
    # Another kind of gene group is not an ortholog group, an empty Ensembl
    # list names nothing, and an authority without an identifier is no link.
    assert report_xrefs({"gene_groups": [{"id": "1", "method": "Other"}], "ensembl_gene_ids": [],
                         "nomenclature_authority": {"authority": "SGD"}}, "1") == {}
    # Chicken UNC13A's group is anchored on human GeneID 23025; the page to
    # link is the chicken gene's own.
    assert report_xrefs({"gene_groups": [{"id": "23025", "method": "NCBI Ortholog"}]}, 430487) == {
        "NCBI Ortholog": "430487"}
    # Each authority's ID is kept as NCBI writes it.
    assert report_xrefs({"nomenclature_authority": {"authority": "VGNC", "identifier": "VGNC:38516"}}, "1") == {
        "VGNC": "VGNC:38516"}


def test_interpro_domains_one_per_entry_preferring_pfam():
    matches = [
        {"db": "SMART", "id": "SM00382", "interpro": "IPR003593", "name": "AAA+ ATPase domain", "locations": [[10, 200]]},
        {"db": "Pfam", "id": "PF00004", "interpro": "IPR003593", "name": "AAA+ ATPase domain", "locations": [[12, 190]]},
        {"db": "CDD", "id": "cd00009", "interpro": None, "name": None, "locations": [[10, 180]]},
        {"db": "PROSITE", "id": "PS00017", "interpro": "IPR017871", "name": "ATP-binding site", "locations": [[20, 27]]},
        {"db": "PROSITE", "id": "PS50893", "interpro": "IPR003439", "name": "ABC transporter-like", "locations": [[300, 540]]},
        {"db": "PANTHER", "id": "PTHR1", "interpro": "IPR999999", "name": "ATPase family", "locations": [[1, 600]]},
    ]
    assert interpro_domains(matches) == [
        {"name": "AAA+ ATPase domain", "type": "Domain", "start": 12, "end": 190,
         "source": "Pfam", "accession": "PF00004", "interpro": "IPR003593"},
        {"name": "ABC transporter-like", "type": "Domain", "start": 300, "end": 540,
         "source": "PROSITE", "accession": "PS50893", "interpro": "IPR003439"},
    ]


def test_curated_domains_hide_the_interpro_copy_of_the_same_region():
    curated = [{"name": "BRCT 1", "type": "Domain", "start": 1642, "end": 1736}]
    computed = [
        {"name": "BRCT domain", "type": "Domain", "start": 1646, "end": 1729, "source": "Pfam"},
        {"name": "BRCA1, serine-rich domain", "type": "Domain", "start": 345, "end": 508, "source": "Pfam"},
    ]
    merged = merge_domains(curated, computed)
    assert [(d["name"], d["source"]) for d in merged] == [
        ("BRCA1, serine-rich domain", "Pfam"), ("BRCT 1", "UniProt"),
    ]


def test_sequence_key_is_uniprot_crc64():
    egfr = json.loads((FIXTURES / "uniprot_P00533_egfr.json").read_text())
    assert sequence_key(egfr["sequence"]["value"] + "*") == (egfr["sequence"]["crc64"], egfr["sequence"]["length"])


def test_go_obo_and_interpro2go_parse_to_aspects():
    obo = textwrap.dedent("""\
        format-version: 1.2

        [Term]
        id: GO:0005524
        name: ATP binding
        namespace: molecular_function

        [Term]
        id: GO:0000001
        name: mitochondrion inheritance
        namespace: biological_process
        is_obsolete: true

        [Typedef]
        id: part_of
        name: part of
        """)
    terms = parse_go_obo(obo)
    assert terms == {"GO:0005524": ("F", "ATP binding")}

    i2g = textwrap.dedent("""\
        !date: 2026/08/22 19:05:25
        InterPro:IPR003439 ABC transporter-like, ATP-binding domain > GO:ATP binding ; GO:0005524
        InterPro:IPR003439 ABC transporter-like, ATP-binding domain > GO:mitochondrion inheritance ; GO:0000001
        """)
    assert parse_interpro2go(i2g, terms) == {"IPR003439": [{"id": "GO:0005524", "term": "ATP binding", "aspect": "F"}]}


def test_whole_taxon_is_fetched_only_when_linked_entries_are_too_few(monkeypatch):
    counts = {}
    fetched = []
    monkeypatch.setattr(UniProtService, "count_entries", lambda query: counts[query])
    monkeypatch.setattr(UniProtService, "fetch_entries",
                        lambda query, fields=None: (fetched.append(query) or [{}], "2026_03"))

    linked = "(taxonomy_id:1) AND ((database:RefSeq) OR (database:GeneID))"
    everything = "(taxonomy_id:1)"

    counts.update({linked: 136, everything: 42_189})  # sorghum-like
    UniProtService.fetch_taxon_entries(1, coding_genes=28_128)
    counts.update({linked: 39_712, everything: 210_788})  # human-like
    UniProtService.fetch_taxon_entries(1, coding_genes=19_934)
    counts.update({linked: 5, everything: 400_000})  # too big to pull whole
    UniProtService.fetch_taxon_entries(1, coding_genes=20_000)

    assert fetched == [everything, linked, linked]


# --- the Rails contract ------------------------------------------------------
#
# tests/fixtures/gene_records_yeast.jsonl and spec/fixtures/gene_records/
# genes.jsonl are the same two real records (a tRNA and SLA1 from the yeast
# pass, 2026-09-29), byte for byte. GeneRecordIngester's spec ingests the Rails
# copy; these assert the copy still looks like what the builder emits and that
# every key has a column to land in. GeneRecordIngester keeps only real
# columns, so a key with no column would vanish silently.

RAILS_FIXTURE = Path(__file__).resolve().parents[2] / "spec" / "fixtures" / "gene_records" / "genes.jsonl"
SCHEMA = Path(__file__).resolve().parents[2] / "db" / "schema.rb"


def gene_columns() -> set[str]:
    import re

    text = SCHEMA.read_text()
    block = text[text.index('create_table "genes"'):]
    block = block[:block.index("\n  end\n")]
    return set(re.findall(r'^\s+t\.\w+ "(\w+)"', block, flags=re.M))


def test_both_trees_hold_the_same_gene_record_fixture():
    assert (FIXTURES / "gene_records_yeast.jsonl").read_bytes() == RAILS_FIXTURE.read_bytes()


def test_the_fixture_has_the_keys_the_builder_emits(annotation):
    loci, gene_proteins, _ = annotation
    records, _ = build(loci, gene_proteins)
    emitted = set(next(iter(records.values())))
    for line in RAILS_FIXTURE.read_text().splitlines():
        assert set(json.loads(line)) == emitted


def test_every_record_key_is_a_genes_column(annotation):
    loci, gene_proteins, _ = annotation
    records, _ = build(loci, gene_proteins)
    missing = set(next(iter(records.values()))) - gene_columns()
    assert not missing, f"gene record keys with no genes column: {sorted(missing)}"
