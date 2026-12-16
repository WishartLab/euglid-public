"""MANE Select from NCBI's MANE release summary, and the gene-records pass's use of it."""
from __future__ import annotations

import gzip

import pytest

from pipelines import gene_records as pipeline
from tools import MANEService

HEADER = ("#NCBI_GeneID\tEnsembl_Gene\tHGNC_ID\tsymbol\tname\tRefSeq_nuc\tRefSeq_prot\t"
          "Ensembl_nuc\tEnsembl_prot\tMANE_status\tGRCh38_chr\tchr_start\tchr_end\tchr_strand\n")
ROWS = [
    "GeneID:9994\tENSG00000118412.13\tHGNC:1510\tCASP8AP2\tcaspase 8 associated protein 2\t"
    "NM_001137667.2\tNP_001131139.1\tENST00000551028.6\tENSP00000448245.1\tMANE Select\t6\t1\t2\t+\n",
    "GeneID:3784\tENSG00000053918.18\tHGNC:6294\tKCNQ1\tpotassium channel\t"
    "NM_000218.3\tNP_000209.2\tENST00000155840.12\tENSP00000155840.2\tMANE Select\t11\t1\t2\t+\n",
    "GeneID:3784\tENSG00000053918.18\tHGNC:6294\tKCNQ1\tpotassium channel\t"
    "NM_181798.2\tNP_861463.1\tENST00000335475.6\tENSP00000334497.5\tMANE Plus Clinical\t11\t1\t2\t+\n",
]


def summary_bytes() -> bytes:
    return gzip.compress((HEADER + "".join(ROWS)).encode())


def test_parse_summary_keeps_mane_select_by_gene_id():
    mapping = MANEService.parse_summary([HEADER, *ROWS])

    # MANE Plus Clinical is a second transcript; the gene's one protein is Select's.
    assert mapping == {"9994": "NM_001137667.2", "3784": "NM_000218.3"}


def test_parse_summary_refuses_an_empty_file():
    with pytest.raises(ValueError):
        MANEService.parse_summary([])


def test_applies_only_to_grch38():
    assert MANEService.applies_to("GCF_000001405.40")
    assert not MANEService.applies_to("GCF_009914755.1")  # T2T-CHM13
    assert not MANEService.applies_to("GCF_000001635.27")  # mouse
    assert not MANEService.applies_to(None)


class FakeResponse:
    def __init__(self, *, text: str = "", content: bytes = b""):
        self.status_code = 200
        self.text = text
        self.content = content


def test_load_takes_the_newest_listed_release_and_caches_it(tmp_path, monkeypatch):
    calls = []
    listing = ('<a href="MANE.GRCh38.v1.4.summary.txt.gz">x</a> '
               '<a href="MANE.GRCh38.v1.10.summary.txt.gz">x</a> '
               '<a href="MANE.GRCh38.v1.5.summary.txt.gz">x</a>')

    def get(url, *, timeout, attempts=3):
        calls.append(url)
        if url == MANEService.MANE_CURRENT_URL:
            return FakeResponse(text=listing)
        assert url.endswith("MANE.GRCh38.v1.10.summary.txt.gz")
        return FakeResponse(content=summary_bytes())

    monkeypatch.setattr(MANEService, "_get", get)
    mapping, meta = MANEService.load_mane_select(tmp_path)

    assert mapping["9994"] == "NM_001137667.2"
    assert meta == {"mane_release": "1.10", "mane_select_genes": 2}
    assert (tmp_path / "MANE.GRCh38.v1.10.summary.txt.gz").exists()

    # A second load inside the cache window reads the file, not NCBI.
    calls.clear()
    assert MANEService.load_mane_select(tmp_path)[1]["mane_release"] == "1.10"
    assert calls == []


def test_load_raises_when_nothing_is_listed(tmp_path, monkeypatch):
    monkeypatch.setattr(MANEService, "_get", lambda url, **kw: FakeResponse(text="<html></html>"))

    with pytest.raises(RuntimeError, match="no MANE"):
        MANEService.load_mane_select(tmp_path)


@pytest.mark.parametrize("accession, expect_mane", [("GCF_000001405.40", True), ("GCF_000146045.2", False)])
def test_gene_records_hands_mane_select_to_the_walk_for_grch38_only(tmp_path, monkeypatch, accession, expect_mane):
    monkeypatch.setattr(pipeline.settings, "work_dir", tmp_path)
    monkeypatch.setattr(pipeline.MANEService, "load_mane_select",
                        lambda cache_dir: ({"9994": "NM_001137667.2"}, {"mane_release": "1.5"}))
    seen = {}

    def walk(gff, **kwargs):
        seen.update(kwargs)
        return [], {}

    monkeypatch.setattr(pipeline, "walk_annotation", walk)
    # No loci ends the pass early; the walk's arguments are what is tested.
    with pytest.raises(ValueError, match="no gene loci"):
        pipeline.build_gene_artifacts(accession, {"gff": "unused"}, out_dir=tmp_path / "out",
                                      work_dir=tmp_path / "work", valid_seqids=None, organism_id=None)

    assert seen["preferred_transcripts"] == ({"9994": "NM_001137667.2"} if expect_mane else None)
