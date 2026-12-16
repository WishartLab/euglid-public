"""The pea atlas network builder: xlsx reading, v1a -> RefSeq mapping, co-expression links."""
import zipfile

import numpy as np
import pytest

from scripts import build_pea_atlas_network as pea


def _xlsx(path, sheets):
    """A minimal workbook with inline-string cells; `sheets` is a list of row lists."""
    ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    rel_ns = 'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"'
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("xl/workbook.xml", f'<workbook {ns} {rel_ns}><sheets>' + "".join(
            f'<sheet name="S{i}" sheetId="{i + 1}" r:id="rId{i + 1}"/>' for i in range(len(sheets))) + "</sheets></workbook>")
        z.writestr("xl/_rels/workbook.xml.rels",
                   '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' + "".join(
                       f'<Relationship Id="rId{i + 1}" Target="worksheets/sheet{i + 1}.xml" Type="ws"/>'
                       for i in range(len(sheets))) + "</Relationships>")
        for i, rows in enumerate(sheets):
            body = ""
            for r, row in enumerate(rows, start=1):
                cells = "".join(
                    f'<c r="{chr(65 + c)}{r}" t="inlineStr"><is><t>{v}</t></is></c>' if isinstance(v, str)
                    else f'<c r="{chr(65 + c)}{r}"><v>{v}</v></c>'
                    for c, v in enumerate(row) if v != "")
                body += f'<row r="{r}">{cells}</row>'
            z.writestr(f"xl/worksheets/sheet{i + 1}.xml", f"<worksheet {ns}><sheetData>{body}</sheetData></worksheet>")


def test_reads_atlas_conditions_and_v1a_rows(tmp_path):
    path = tmp_path / "atlas.xlsx"
    _xlsx(path, [[["info"]], [["Transcriptomics atlas"], ["", "Morin_Leaf_WW", "Huang_CDC_Anther"],
                              ["Psat1g000040", 28.5, 31], ["Psat0s1639g0160", 1, 2], ["note", 5, 5]]])
    conditions, genes, matrix = pea.read_atlas(path)
    assert conditions == ["Morin_Leaf_WW", "Huang_CDC_Anther"]
    assert genes == ["Psat1g000040", "Psat0s1639g0160"]
    assert matrix.tolist() == [[28.5, 31.0], [1.0, 2.0]]


def test_reads_tf_families_and_rejects_a_catalogue_without_tfs(tmp_path):
    good, bad = tmp_path / "tf.xlsx", tmp_path / "empty.xlsx"
    _xlsx(good, [[["Table 1"], ["Gene ID", "TF family"], ["Psat1g083200", "LBD"], ["Psat0s1639g0160", "AP2"]]])
    _xlsx(bad, [[["Table 1"], ["Gene ID", "TF family"]]])
    assert pea.read_tf_catalogue(good) == {"Psat1g083200": "LBD", "Psat0s1639g0160": "AP2"}
    with pytest.raises(ValueError, match="no v1a TF rows"):
        pea.read_tf_catalogue(bad)


def test_v1a_chromosome_comes_from_the_gene_id():
    assert pea.v1a_chromosome("Psat3g204880") == "chr3"
    assert pea.v1a_chromosome("Psat0s1639g0160") is None
    assert pea.v1a_gene("Psat3g204880.2") == "Psat3g204880"


def _hit(gene, bits, pident=99.0, cov=1.0, runner_up=0.0):
    return {"gene": gene, "bits": bits, "pident": pident, "qcov": cov, "scov": cov, "runner_up": runner_up}


def test_mapping_keeps_only_strict_unambiguous_reciprocal_hits_on_matching_chromosomes():
    forward = {
        "Psat1g000010": _hit("101", 500),                      # mapped
        "Psat1g000020": _hit("102", 500),                      # mapped (sets the chr1 majority)
        "Psat1g000030": _hit("103", 500, pident=90),           # weak identity
        "Psat1g000040": _hit("104", 500, runner_up=490),       # a paralog scores nearly as well
        "Psat1g000050": _hit("105", 500),                      # reciprocal hit is another gene
        "Psat1g000060": _hit("201", 500),                      # lands on the wrong chromosome
    }
    reverse = {g: _hit(a, 500) for a, h in forward.items() for g in [h["gene"]]}
    reverse["105"] = _hit("Psat1g999999", 600)
    chromosomes = {"101": "NC_1", "102": "NC_1", "103": "NC_1", "104": "NC_1", "105": "NC_1", "201": "NC_2"}
    status = {g: m["status"] for g, m in pea.map_genes(forward, reverse, chromosomes).items()}
    assert status == {"Psat1g000010": "mapped", "Psat1g000020": "mapped", "Psat1g000030": "weak_match",
                      "Psat1g000040": "ambiguous", "Psat1g000050": "not_reciprocal",
                      "Psat1g000060": "other_chromosome"}


def test_best_hits_takes_the_best_isoform_and_remembers_the_runner_up_gene(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text("Psat1g000010.1\t101\t99\t100\t100\t100\t0\t300\n"
                    "Psat1g000010.2\t101\t99\t100\t100\t100\t0\t400\n"
                    "Psat1g000010.1\t102\t80\t100\t100\t100\t0\t350\n")
    hit = pea.best_hits(path, pea.v1a_gene, str)["Psat1g000010"]
    assert (hit["gene"], hit["bits"], hit["runner_up"]) == ("101", 400.0, 350.0)


def _mapping(names):
    return {g: {"status": "mapped", "gene_id": str(1000 + i)} for i, g in enumerate(names)}


def test_links_need_coexpression_within_studies_not_just_between_them():
    rng = np.random.default_rng(7)
    conditions = [f"{s}_c{i}" for s in ("Alpha", "Beta", "Gamma") for i in range(8)]
    genes = ["Psat1g000010", "Psat1g000020", "Psat1g000030"] + [f"Psat2g{i:06d}" for i in range(60)]
    log = rng.normal(8, 1, (len(genes), len(conditions)))
    tf_signal = rng.normal(0, 1.5, len(conditions))
    log[0] = 8 + tf_signal                                   # TF
    log[1] = 7 + tf_signal + rng.normal(0, 0.05, len(conditions))  # follows the TF within every study
    study_offset = np.repeat([0.0, 4.0, 8.0], 8)
    log[2] = 5 + study_offset + rng.normal(0, 1, len(conditions))  # only differs between studies
    log[0] += study_offset                                   # the TF also has the study offsets
    log[1] += study_offset
    matrix = np.exp2(log) - 1
    links, stats = pea.coexpression_links(conditions, genes, matrix, {"Psat1g000010": "MYB"}, _mapping(genes))
    targets = {link["target_v1a"] for link in links}
    assert "Psat1g000020" in targets
    assert "Psat1g000030" not in targets
    assert stats["studies"] == 3 and stats["tfs_scored"] == 1
    assert all(link["tf_gene_id"] == "1000" and link["tf_family"] == "MYB" for link in links)
    assert all(link["mutual_rank"] <= 10 and link["mutual_rank_centred"] <= 10 for link in links)


def test_flat_genes_do_not_break_ranking_and_a_lone_tf_without_partners_fails_loudly():
    conditions = [f"S{i % 2}_c{i}" for i in range(10)]
    genes = ["Psat1g000010", "Psat1g000020"]
    matrix = np.array([[50.0] * 10, [float(i) * 10 for i in range(10)]])
    with pytest.raises(ValueError, match="no catalogue TF"):
        pea.coexpression_links(conditions, genes, matrix, {"Psat1g000010": "MYB"}, _mapping(genes))
    r, mr = pea.mutual_ranks(np.array([[1.0, 1.0, 1.0], [1.0, 2.0, 3.0], [3.0, 2.0, 1.0]]), np.array([0]))
    assert not np.isnan(r).any() and np.isinf(mr[0, 0])
