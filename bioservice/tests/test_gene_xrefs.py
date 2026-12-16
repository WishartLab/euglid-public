"""The gene link-out backfill: NCBI gene reports in, identifiers out, inline."""
from __future__ import annotations

from pipelines import gene_xrefs
from schemas import GeneXrefsRequest

REPORTS = {
    "850504": {"nomenclature_authority": {"authority": "SGD", "identifier": "S000001855"},
               "gene_groups": [{"id": "850504", "method": "NCBI Ortholog"}]},
    "852159": {"nomenclature_authority": {"authority": "SGD", "identifier": "S000002153"}},
    "672": {"nomenclature_authority": {"authority": "HGNC", "identifier": "HGNC:1100"},
            "ensembl_gene_ids": ["ENSG00000012048"],
            "gene_groups": [{"id": "672", "method": "NCBI Ortholog"}]},
    "119301997": {},  # wild emmer: NCBI has nothing to add
}


def request(*gene_ids):
    return GeneXrefsRequest(job_id="test", accession="GCF_000146045.2", gene_ids=list(gene_ids))


def test_returns_only_the_gene_ids_whose_report_adds_something(monkeypatch):
    calls = []

    def fake_fetch(ids, work_dir, chunk_size=5000):
        calls.append(list(ids))
        return {i: REPORTS[i] for i in ids if i in REPORTS}

    monkeypatch.setattr(gene_xrefs, "fetch_gene_reports", fake_fetch)
    result = gene_xrefs.run(request("850504", "852159", "850504", "672", "119301997", "999"))

    assert result.success
    # Each GeneID is asked for once, in the order Rails sent them.
    assert calls == [["850504", "852159", "672", "119301997", "999"]]
    assert result.xrefs == {
        "850504": {"SGD": "S000001855", "NCBI Ortholog": "850504"},
        "852159": {"SGD": "S000002153"},
        "672": {"HGNC": "HGNC:1100", "Ensembl": "ENSG00000012048", "NCBI Ortholog": "672"},
    }
    assert result.stats == {
        "requested": 5, "reports": 4, "genes_with_xrefs": 3,
        "ensembl": 1, "ncbi_ortholog": 2, "authorities": {"SGD": 2, "HGNC": 1},
    }


def test_no_gene_ids_means_no_ncbi_call(monkeypatch):
    def never(*_args, **_kwargs):
        raise AssertionError("fetched reports for an empty request")

    monkeypatch.setattr(gene_xrefs, "fetch_gene_reports", never)
    result = gene_xrefs.run(request())
    assert result.success and result.xrefs == {} and result.stats["requested"] == 0


def test_a_failed_fetch_is_reported_rather_than_raised(monkeypatch):
    def boom(*_args, **_kwargs):
        raise RuntimeError("gene reports (5000/6477) failed after 3 attempts")

    monkeypatch.setattr(gene_xrefs, "fetch_gene_reports", boom)
    result = gene_xrefs.run(request("850504"))
    assert not result.success
    assert result.error == "RuntimeError: gene reports (5000/6477) failed after 3 attempts"
    assert result.xrefs == {}
