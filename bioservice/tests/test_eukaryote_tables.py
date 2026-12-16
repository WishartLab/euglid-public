"""The Parquet tables behind other-eukaryote results, against the record_payload rows and
the matches() predicate the JSON pages and saved selections were built with."""
import itertools
import json
import shutil
import subprocess
from pathlib import Path

import pysam
import pytest

import variants.eukaryote_tables as tables_module
from config import settings
from pipelines.eukaryote_vcf import detail, export, publish_tables, record_payload, upgrade
from schemas import EukaryoteFilters, EukaryoteResultQuery
from variants import eukaryote_results
from variants.eukaryote_tables import ResultTables, build_tables, open_result

ASSEMBLY = "GCF_000001735.4"
CONTIGS = {"I": 1000, "II": 500}
ANN_HEADER = ("##INFO=<ID=ANN,Number=.,Type=String,Description=\"Functional annotations: 'Allele | Annotation | "
              "Annotation_Impact | Gene_Name | Gene_ID | Feature_Type | Feature_ID | Transcript_BioType | Rank | HGVS.c | "
              "HGVS.p | cDNA.pos / cDNA.length | CDS.pos / CDS.length | AA.pos / AA.length | Distance | ERRORS / WARNINGS / INFO'\">\n")
HEADER = ("##fileformat=VCFv4.2\n##contig=<ID=I,length=1000>\n##contig=<ID=II,length=500>\n" + ANN_HEADER +
          '##INFO=<ID=EUK_OLD,Number=.,Type=String,Description="Original record">\n'
          '##INFO=<ID=known_RS,Number=1,Type=String,Description="Known identifier">\n'
          '##INFO=<ID=known_AF,Number=A,Type=Float,Description="Frequency">\n'
          '##FILTER=<ID=LowQual,Description="Low quality">\n'
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
          '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
          '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">\n')
SAMPLES = ("leaf", "root")


def ann(allele, consequence, impact, gene, gene_id, transcript, warnings=""):
    return (f"{allele}|{consequence}|{impact}|{gene}|{gene_id}|transcript|{transcript}|protein_coding|1/1|c.1A>G|"
            f"p.Met1Val|1/9|1/9|1/3||{warnings}")


RECORDS = [
    # contig pos ref alt qual filter annotations info-extra calls(leaf, root)
    ("I", 10, "G", "T", "50", "PASS", [ann("T", "synonymous_variant", "LOW", "geneA", "a", "tx1"),
                                      ann("T", "stop_gained", "HIGH", "geneB", "b", "tx2")],
     "known_RS=rs1;known_AF=0.25;EUK_OLD=I|10|G|T,C|1", ("0/1:30:50", "0/0:20:40")),
    ("I", 10, "G", "C", ".", ".", [ann("C", "missense_variant", "MODERATE", "geneA", "a", "tx1")],
     "EUK_OLD=I|10|G|T,C|2", ("1/1:.:60", "./.:.:.")),
    ("I", 20, "A", "AT", "30", "LowQual", [ann("AT", "frameshift_variant", "HIGH", "geneB", "b", "tx2"),
                                          ann("AT", "intron_variant", "MODIFIER", "geneA", "a", "tx1")],
     None, ("0|1:5:10", "1|1:50:99")),
    ("I", 30, "ACG", "A", "99", "PASS", [ann("A", "brand_new_term&splice_region_variant", "LOW", "geneC", "c", "tx3",
                                             "WARNING_TRANSCRIPT_INCOMPLETE")],
     "known_RS=rs2", ("0/0:10:10", "0/1:12:30")),
    ("II", 5, "C", "G", "10", "PASS", [ann("G", "upstream_gene_variant", "MODIFIER", "geneD", "d", "tx4"),
                                       ann("G", "downstream_gene_variant", "MODIFIER", "GENEB", "b2", "tx5")],
     None, ("1:7:20", "0:7:20")),
    ("II", 7, "T", "A", "5", "PASS", [ann("A", "intergenic_region", "MODIFIER", "", "", "")],
     None, ("0/1:3:5", "0/1:40:80")),
]


def write_vcf(directory, records=RECORDS, samples=SAMPLES, name="annotated.vcf.gz"):
    lines = [HEADER + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO" + ("\tFORMAT\t" + "\t".join(samples) if samples else "") + "\n"]
    for contig, position, ref, alt, qual, filter_, annotations, extra, calls in records:
        info = ";".join(part for part in ([f"ANN={','.join(annotations)}"] if annotations else []) + ([extra] if extra else [])) or "."
        row = [contig, str(position), ".", ref, alt, qual, filter_, info]
        if samples:
            row += ["GT:DP:GQ", *calls[:len(samples)]]
        lines.append("\t".join(row) + "\n")
    plain = directory / (name + ".tmp.vcf")
    plain.write_text("".join(lines))
    path = directory / name
    subprocess.run(["bcftools", "view", "-Oz", "-o", str(path), str(plain)], check=True, capture_output=True)
    subprocess.run(["bcftools", "index", "--csi", str(path)], check=True, capture_output=True)
    plain.unlink()
    return path


def payloads(path):
    with pysam.VariantFile(str(path)) as vcf:
        samples = list(vcf.header.samples)
        return [record_payload(record, ASSEMBLY, samples) | {"ordinal": index} for index, record in enumerate(vcf)]


def page_row(payload):
    return {key: value for key, value in payload.items() if key not in {"annotations", "calls", "info"}}


def reference_matches(row, filters):
    """matches() as eukaryote_vcf had it before results became tables."""
    if filters.get("contig") and row["contig"] != filters["contig"]:
        return False
    if filters.get("start") and row["position"] < filters["start"]:
        return False
    if filters.get("end") and row["position"] > filters["end"]:
        return False
    if filters.get("pass_only") and row["filter"] != ["PASS"]:
        return False
    # The legend's tiers: the representative consequence's impact, not any transcript's.
    if filters.get("impacts") is not None and row["impact"] not in filters["impacts"]:
        return False
    if any(filters.get(key) for key in ("gene", "impact", "consequence")) and not any(
        (not filters.get("gene") or filters["gene"].casefold() in {a["gene"].casefold(), a["gene_id"].casefold()})
        and (not filters.get("impact") or a["impact"] == filters["impact"])
        and (not filters.get("consequence") or filters["consequence"] in a["consequences"])
        for a in row["annotations"]
    ):
        return False
    if filters.get("sample"):
        call = row["calls"].get(filters["sample"])
        if not call or call["dosage"] < 1:
            return False
        for option, field in (("min_depth", "depth"), ("min_gq", "genotype_quality")):
            if filters.get(option) is not None and (call[field] is None or call[field] < filters[option]):
                return False
    return True


@pytest.fixture
def result(tmp_path, monkeypatch):
    """A published schema-2 result under an uploads directory, built from RECORDS."""
    monkeypatch.setattr(settings, "uploads_dir", tmp_path / "uploads")
    monkeypatch.setattr(settings, "data_dir", tmp_path)
    base = tmp_path / "uploads" / "job_abc123" / "eukaryote"
    base.mkdir(parents=True)
    vcf = write_vcf(base)
    genes = [{"id": "a", "name": "geneA", "contig": "I", "start": 1, "end": 15, "strand": 1},
             {"id": "b", "name": "geneB", "contig": "I", "start": 5, "end": 40, "strand": -1},
             {"id": "c", "name": "geneC", "contig": "I", "start": 25, "end": 60, "strand": 1},
             {"id": "d", "name": "geneD", "contig": "II", "start": 1, "end": 20, "strand": 1},
             {"id": "z", "name": "geneZ", "contig": "II", "start": 300, "end": 400, "strand": 1}]
    reference = {"assembly_accession": ASSEMBLY, "contigs": CONTIGS, "bundle_digest": "a" * 64}
    manifest = publish_tables(vcf, base, reference, {"inputs": {}}, gene_models=genes)
    return base, manifest, payloads(vcf)


def query(base, **fields):
    return EukaryoteResultQuery(job_id="job_abc123", manifest_path=str(base / "manifest.json"), **fields)


def test_rows_are_the_json_pages_rows(result):
    base, manifest, expected = result
    assert manifest["schema_version"] == 2 and manifest["total"] == len(RECORDS)
    tables = open_result(base / "manifest.json")
    assert tables.rows({}, 0) == [page_row(row) for row in expected]
    # The representative is the first by (impact, gene ID, transcript); rows keep catalogue IDs and the old record.
    assert expected[0]["gene"] == "geneB" and expected[0]["known"] == ["rs1"] and expected[0]["original_record"] == "I|10|G|T,C|1"


FILTERS = [
    {}, {"impact": "HIGH"}, {"impact": "LOW"}, {"consequence": "missense_variant"}, {"consequence": "brand_new_term"},
    {"consequence": "splice_region_variant"}, {"gene": "GENEA"}, {"gene": "b"}, {"gene": "geneb"}, {"gene": "nothing"},
    {"gene": "geneA", "impact": "HIGH"}, {"gene": "geneB", "impact": "HIGH"}, {"impact": "LOW", "consequence": "stop_gained"},
    {"impact": "HIGH", "consequence": "stop_gained"}, {"gene": "geneA", "consequence": "intron_variant", "impact": "MODIFIER"},
    {"contig": "I"}, {"contig": "I", "start": 15, "end": 30}, {"pass_only": True}, {"sample": "leaf"},
    {"sample": "leaf", "min_depth": 0}, {"sample": "root", "min_gq": 40}, {"sample": "root", "min_depth": 12, "min_gq": 30},
    {"sample": "leaf", "impact": "MODIFIER", "pass_only": True},
    {"impacts": ["HIGH"]}, {"impacts": ["LOW", "MODIFIER"]}, {"impacts": ["MODERATE"], "impact": "HIGH"},
    {"impacts": ["HIGH", "MODERATE"], "gene": "geneA"}, {"impacts": ["MODIFIER"], "contig": "II"},
]


@pytest.mark.parametrize("filters", FILTERS)
def test_filters_keep_exactly_what_matches_kept(result, filters):
    base, _, expected = result
    tables = open_result(base / "manifest.json")
    wanted = [row["ordinal"] for row in expected if reference_matches(row, filters)]
    assert tables.selected_ordinals(filters) == wanted
    assert tables.summary(filters)["total"] == len(wanted)
    assert [row["ordinal"] for row in tables.rows(filters, 0)] == wanted


def test_a_bare_locus_tag_finds_prefixed_gene_ids(tmp_path, monkeypatch):
    # NCBI annotations name genes "gene-<locus tag>", Ensembl GFF3 "gene:<ID>"; readers type the bare tag.
    monkeypatch.setattr(settings, "uploads_dir", tmp_path / "uploads")
    base = tmp_path / "uploads" / "job_ncbi" / "eukaryote"
    base.mkdir(parents=True)
    records = [
        ("I", 10, "G", "T", "50", "PASS", [ann("T", "missense_variant", "MODERATE", "NAC001", "gene-AT1G01010", "tx1")],
         None, ()),
        ("I", 20, "A", "C", "50", "PASS", [ann("C", "intron_variant", "MODIFIER", "ARV1", "gene:AT1G01020", "tx2")],
         None, ()),
        ("I", 30, "A", "C", "50", "PASS", [ann("C", "intron_variant", "MODIFIER", "XAT1G01010", "gene-XAT1G01010", "tx3")],
         None, ()),
    ]
    vcf = write_vcf(base, records, samples=())
    publish_tables(vcf, base, {"assembly_accession": ASSEMBLY, "contigs": CONTIGS}, {}, gene_models=[])
    tables = open_result(base / "manifest.json")
    for gene, wanted in (("AT1G01010", [0]), ("at1g01010", [0]), ("gene-AT1G01010", [0]), ("NAC001", [0]),
                         ("AT1G01020", [1]), ("gene:AT1G01020", [1]), ("G01010", []), ("gene-", [])):
        assert tables.selected_ordinals({"gene": gene}) == wanted, gene


def test_summary_counts_match_the_published_tallies(result):
    base, manifest, expected = result
    summary = open_result(base / "manifest.json").summary({})
    assert summary["counts"]["impact"] == dict(manifest["counts"]["impact"])
    assert summary["counts"]["consequence"] == dict(manifest["counts"]["consequence"])
    assert summary["counts"]["contig"] == {"I": 4, "II": 2}
    assert manifest["counts"]["consequence"]["brand_new_term"] == 1
    assert manifest["warnings"] == {"WARNING_TRANSCRIPT_INCOMPLETE": 1}
    assert json.loads((base / "genes.json").read_text()) == {"geneA": 3, "geneB": 2, "geneC": 1, "geneD": 1, "GENEB": 1}
    assert json.loads((base / "density.json").read_text())["I"][0] == 2


def test_unknown_sample_is_refused(result):
    base, _, _ = result
    with pytest.raises(ValueError, match="Unknown sample"):
        open_result(base / "manifest.json").selected_ordinals({"sample": "stem"})


def test_chunked_builds_and_deep_pages_agree(tmp_path, monkeypatch):
    many = []
    for index in range(1, 241):
        impact = ("HIGH", "MODERATE", "LOW", "MODIFIER")[index % 4]
        many.append(("I", index, "A", "G", "1", "PASS", [ann("G", "missense_variant" if index % 3 else "intron_variant", impact,
                                                             f"g{index % 7}", f"id{index % 7}", f"t{index}")], None, ()))
    monkeypatch.setattr(tables_module, "CHUNK_ROWS", 37)
    monkeypatch.setattr(settings, "eukaryote_table_workers", 3)
    vcf = write_vcf(tmp_path, many, samples=())
    built = build_tables(vcf, tmp_path, ASSEMBLY, CONTIGS)
    assert built["total"] == 240 and len(built["tables"]["parts"]["variants"]) == 7
    manifest = {"schema_version": 2, "tables": built["tables"], "samples": [], "total": 240,
                "reference": {"contigs": CONTIGS}}
    tables = ResultTables(tmp_path, manifest)
    filters = {"impact": "LOW", "consequence": "missense_variant"}
    wanted = tables.selected_ordinals(filters)
    monkeypatch.setattr(tables_module, "DIRECT_OFFSET_LIMIT", 0)
    monkeypatch.setattr(tables_module, "BLOCK", 11)
    monkeypatch.setattr(tables_module, "PAGE_SIZE", 7)
    pages = [[row["ordinal"] for row in tables.rows(filters, page)] for page in range(-(-len(wanted) // 7))]
    assert list(itertools.chain(*pages)) == wanted
    assert tables.position(filters, wanted[20]) == {"ordinal": wanted[20], "page": 2, "place": 21}
    assert tables.position(filters, 0)["page"] is None
    with pytest.raises(ValueError, match="out of range"):
        tables.rows(filters, len(pages))


@pytest.mark.parametrize("record,message", [
    (("I", 40, "G", "T", ".", ".", [], None, ()), "Missing SnpEff annotation at I:40"),
    (("I", 40, "G", "T", ".", ".", ["T|HIGH"], None, ()), "invalid ANN"),
    (("I", 40, "G", "T", ".", ".", [ann("T", "stop_gained", "HIGH", "g", "g", "t", "ERROR_CHROMOSOME_NOT_FOUND")], None, ()),
     "could not annotate a variant: ERROR_CHROMOSOME_NOT_FOUND"),
    (("I", 40, "G", "T,C", ".", ".", [ann("T", "stop_gained", "HIGH", "g", "g", "t")], None, ()), "multiallelic"),
])
def test_unusable_annotation_fails_the_build(tmp_path, record, message):
    vcf = write_vcf(tmp_path, [RECORDS[0][:6] + ([ann("T", "synonymous_variant", "LOW", "g", "g", "t")], None, ()),
                               record], samples=())
    with pytest.raises(ValueError, match=message):
        build_tables(vcf, tmp_path, ASSEMBLY, CONTIGS)


def test_a_repeated_allele_fails_the_build(tmp_path):
    good = [ann("T", "synonymous_variant", "LOW", "g", "g", "t")]
    vcf = write_vcf(tmp_path, [("I", 4, "G", "T", ".", ".", good, None, ()), ("I", 4, "G", "C", ".", ".", good, None, ()),
                               ("I", 4, "G", "T", ".", ".", good, None, ())], samples=())
    with pytest.raises(ValueError, match="Duplicate normalized allele"):
        build_tables(vcf, tmp_path, ASSEMBLY, CONTIGS)


def test_an_empty_vcf_publishes_an_empty_result(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "uploads_dir", tmp_path / "uploads")
    base = tmp_path / "uploads" / "job_e" / "eukaryote"
    base.mkdir(parents=True)
    vcf = write_vcf(base, [], samples=())
    manifest = publish_tables(vcf, base, {"assembly_accession": ASSEMBLY, "contigs": CONTIGS}, {}, gene_models=[])
    assert manifest["total"] == 0 and manifest["pages"] == 0
    tables = open_result(base / "manifest.json")
    assert tables.rows({}, 0) == [] and tables.summary({"impact": "HIGH"})["total"] == 0
    assert eukaryote_results.map_genes(EukaryoteResultQuery(job_id="job_e", manifest_path=str(base / "manifest.json")))["genes"] == []


def test_detail_is_record_payload_from_the_vcf(result):
    base, _, expected = result
    tables = open_result(base / "manifest.json")
    for row in expected:
        assert detail(tables, row["ordinal"]) == row
    assert eukaryote_results.detail(query(base, ordinal=2))["calls"]["root"]["genotype"] == "1|1"
    with pytest.raises(ValueError, match="out of range"):
        eukaryote_results.detail(query(base, ordinal=len(RECORDS)))


def test_export_writes_the_filtered_records_once(result):
    base, _, _ = result
    first = export("job_abc123", str(base / "manifest.json"), 4, {"gene": "geneB"})
    with pysam.VariantFile(first["path"]) as vcf:
        kept = [(record.pos, record.alts[0]) for record in vcf]
    assert kept == [(10, "T"), (20, "AT"), (5, "G")]
    assert Path(first["path"] + ".csi").exists()
    assert export("job_abc123", str(base / "manifest.json"), 4, {"gene": "geneB"}) == first


def test_map_answers_in_the_viewer_shapes(result):
    base, _, _ = result
    columns = eukaryote_results.map_variants(query(base))["columns"]
    assert columns["abs_pos"] == [10, 10, 20, 30, 1005, 1007]
    assert columns["abs_end"] == [10, 10, 20, 32, 1005, 1007]
    assert columns["type"] == [0, 0, 1, 2, 0, 0]
    assert columns["suggested_classification"] == ["HIGH", "MODERATE", "HIGH", "LOW", "MODIFIER", "MODIFIER"]
    rows = open_result(base / "manifest.json").rows({}, 0)
    # The hover's gene and effect are each row's representative consequence.
    assert columns["gene"] == [row["gene"] or None for row in rows]
    assert columns["effect"] == [row["consequence"] or None for row in rows]
    shown = eukaryote_results.map_variants(query(base, filters=EukaryoteFilters(impacts=["HIGH"])))
    assert shown["columns"]["id"] == [0, 2]
    both = eukaryote_results.map_variants(query(base, filters=EukaryoteFilters(impacts=["HIGH"]), impacts=["LOW"]))
    assert both["count"] == 0
    windowed = eukaryote_results.map_variants(query(base, abs_start=21, abs_end=1005, impacts=["LOW", "MODIFIER"]))
    assert windowed["columns"]["id"] == [3, 4]
    capped = eukaryote_results.map_variants(query(base, limit=2))
    assert capped["count"] == 2 and capped["truncated"] is True
    density = eukaryote_results.map_density(query(base, impacts=["HIGH"]))
    assert density["bin_size"] == 2 and sum(density["bins"]["I"]) == 2 and sum(density["bins"]["II"]) == 0
    genes = eukaryote_results.map_genes(query(base))
    assert [(gene["gene_id"], gene["variant_count"]) for gene in genes["genes"]] == [("a", 3), ("b", 2), ("c", 1), ("d", 1)]
    filtered = eukaryote_results.map_genes(query(base, filters=EukaryoteFilters(impact="HIGH")))
    assert [(gene["gene_id"], gene["variant_count"]) for gene in filtered["genes"]] == [("a", 2), ("b", 2)]
    everything = eukaryote_results.map_genes(query(base, all_genes=True))
    assert everything["count"] == 5
    summary = eukaryote_results.summary(query(base, filters=EukaryoteFilters(impact="HIGH")))
    assert summary["total"] == 2 and summary["map"] == {"gene_count": 5, "affected_genes": 2, "unmapped_gene_annotations": 0}
    region = eukaryote_results.region(query(base, region_contig="I", region_start=15, region_end=25))
    assert [row["ordinal"] for row in region["variants"]] == [2]
    assert [gene["id"] for gene in region["genes"]] == ["a", "b", "c"]
    with pytest.raises(ValueError, match="Invalid map region"):
        eukaryote_results.region(query(base, region_contig="I", region_start=20, region_end=10))


def test_a_json_page_result_is_upgraded_in_place(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "uploads_dir", tmp_path / "uploads")
    base = tmp_path / "uploads" / "job_0001" / "eukaryote"
    base.mkdir(parents=True)
    vcf = write_vcf(base)
    genes = [{"id": "a", "name": "geneA", "contig": "I", "start": 1, "end": 15, "strand": 1}]
    fresh = publish_tables(vcf, base, {"assembly_accession": ASSEMBLY, "contigs": CONTIGS}, {"inputs": {"x": 1}}, gene_models=genes)
    # Turn it into what the JSON-page pipeline published: schema 1, no tables.
    shutil.rmtree(base / "tables")
    (base / "pages").mkdir()
    old = {key: value for key, value in fresh.items() if key not in {"tables"}}
    old.update(schema_version=1, pipeline_version="eukaryote-vcf-2",
               checksums={name: value for name, value in fresh["checksums"].items() if not name.startswith("tables/")})
    (base / "manifest.json").write_text(json.dumps(old))
    with pytest.raises(LookupError, match="predates"):
        open_result(base / "manifest.json")
    path = upgrade("job_0001", str(base / "manifest.json"))
    upgraded = json.loads(Path(path).read_text())
    assert upgraded["schema_version"] == 2 and upgraded["pipeline_version"] == "eukaryote-vcf-2"
    assert upgraded["receipt"] == old["receipt"] and upgraded["total"] == len(RECORDS)
    assert (base / "pages").is_dir()  # left for prune_json
    assert not list(base.glob(".tables_*"))
    assert open_result(base / "manifest.json").summary({"impact": "HIGH"})["total"] == 2
    assert upgrade("job_0001", path) == path


def test_requests_outside_the_job_are_refused(result, tmp_path):
    base, _, _ = result
    with pytest.raises(ValueError, match="outside"):
        eukaryote_results.summary(EukaryoteResultQuery(job_id="job_beef", manifest_path=str(base / "manifest.json")))
    with pytest.raises(ValueError, match="Not a published"):
        eukaryote_results.summary(EukaryoteResultQuery(job_id="job_abc123", manifest_path=str(base / "genes.json")))


def test_http_reads_require_the_secret_and_explain_failures(result):
    from fastapi.testclient import TestClient
    import main

    base, _, _ = result
    payload = {"job_id": "job_abc123", "manifest_path": str(base / "manifest.json")}
    headers = {"X-Bio-Service-Secret": settings.bio_service_secret}
    with TestClient(main.app) as client:
        assert client.post("/variants/eukaryote/results/summary", json=payload).status_code == 401
        response = client.post("/variants/eukaryote/results/summary", json=payload, headers=headers)
        assert response.status_code == 200 and response.json()["total"] == len(RECORDS)
        rows = client.post("/variants/eukaryote/results/rows", json={**payload, "page": 0, "filters": {"impact": "HIGH"}}, headers=headers)
        assert [row["ordinal"] for row in rows.json()["variants"]] == [0, 2]
        assert client.post("/variants/eukaryote/results/rows", json={**payload, "page": 9}, headers=headers).status_code == 400
        assert client.post("/variants/eukaryote/results/rows", json={**payload, "page": 0, "filters": {"expression": "x"}},
                           headers=headers).status_code == 422
        old = json.loads((base / "manifest.json").read_text()) | {"schema_version": 1}
        (base / "manifest.json").write_text(json.dumps(old))
        stale = client.post("/variants/eukaryote/results/summary", json=payload, headers=headers)
        assert stale.status_code == 409 and "predates" in stale.json()["detail"]


def test_position_gives_the_page_and_the_place_in_the_filtered_list(result):
    base, _, expected = result
    tables = open_result(base / "manifest.json")
    kept = [row["ordinal"] for row in expected if row["impact"] in ("LOW", "MODIFIER")]
    for place, ordinal in enumerate(kept, start=1):
        assert tables.position({"impacts": ["LOW", "MODIFIER"]}, ordinal) == {"ordinal": ordinal, "page": 0, "place": place}
    left_out = next(row["ordinal"] for row in expected if row["impact"] == "HIGH")
    assert tables.position({"impacts": ["LOW", "MODIFIER"]}, left_out) == {"ordinal": left_out, "page": None, "place": None}


def test_an_empty_impact_list_is_refused():
    with pytest.raises(ValueError):
        EukaryoteFilters(impacts=[])
    with pytest.raises(ValueError):
        EukaryoteFilters(impacts=["SEVERE"])
