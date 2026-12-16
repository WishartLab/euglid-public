"""tools/report_pdf.py and POST /reports/pdf. WeasyPrint runs for real where it is
installed (the pipeline host's `weasyprint` env); a stand-in covers the rest."""
import shutil
import stat
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from tools import report_pdf

SECRET = {"X-Bio-Service-Secret": "change-me-in-production-and-share-with-rails"}
HTML = """<!doctype html><html><head><meta charset="utf-8"><style>
@page { size: A4; @bottom-right { content: "Page " counter(page) " of " counter(pages); } }
</style></head><body><h1>Research variant report</h1><p>KCNQ2 c.1658G&gt;A ≥ 0.001</p></body></html>"""


def fake_weasyprint(tmp_path: Path) -> Path:
    script = tmp_path / "weasyprint"
    script.write_text("#!/bin/bash\nif [ \"$1\" = --version ]; then echo 'WeasyPrint version 69.0'; exit 0; fi\n"
                      "cp \"$3\" \"$4\"\n")
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    return script


def test_renders_the_pdf_atomically_and_says_what_made_it(tmp_path, monkeypatch):
    monkeypatch.setenv("WEASYPRINT_BIN", str(fake_weasyprint(tmp_path)))
    html = tmp_path / "report.html"
    html.write_text(HTML)

    receipt = report_pdf.render(html, tmp_path / "reports" / "report-1-v1.pdf")

    assert receipt["tool"] == "WeasyPrint 69.0"
    assert Path(receipt["pdf_path"]).read_text() == HTML
    assert not list((tmp_path / "reports").glob("*.partial"))


def test_a_host_without_weasyprint_says_so(tmp_path, monkeypatch):
    monkeypatch.setenv("WEASYPRINT_BIN", str(tmp_path / "absent"))
    html = tmp_path / "report.html"
    html.write_text(HTML)

    with pytest.raises(report_pdf.ReportPdfFailed, match="not installed"):
        report_pdf.render(html, tmp_path / "report.pdf")

    import main
    answer = TestClient(main.app).post("/reports/pdf", headers=SECRET,
                                       json={"html_path": str(html), "pdf_path": str(tmp_path / "r.pdf")}).json()
    assert answer["success"] is False and "not installed" in answer["error"]


def test_the_endpoint_answers_for_a_missing_html_file(tmp_path):
    import main
    answer = TestClient(main.app).post("/reports/pdf", headers=SECRET,
                                       json={"html_path": str(tmp_path / "gone.html"), "pdf_path": str(tmp_path / "r.pdf")}).json()
    assert answer["success"] is False and "no such report HTML" in answer["error"]


@pytest.mark.skipif(report_pdf.binary() is None, reason="WeasyPrint is not installed here")
def test_weasyprint_renders_a_real_pdf(tmp_path):
    html = tmp_path / "report.html"
    html.write_text(HTML)

    receipt = report_pdf.render(html, tmp_path / "report.pdf")

    assert Path(receipt["pdf_path"]).read_bytes().startswith(b"%PDF")
    assert receipt["tool"].startswith("WeasyPrint")
