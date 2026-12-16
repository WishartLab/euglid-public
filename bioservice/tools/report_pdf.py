"""A case report's HTML as a PDF, with WeasyPrint (docs/VARIANT_PIPELINE.md,
"Case reports").

Rails renders the report (app/views/case_reports/report.html.erb) and writes it
beside the job's files; this turns it into the PDF a reader downloads. WeasyPrint
(Kozea, BSD) lays out paged HTML and CSS: the page size, running headers, page
numbers and the DRAFT mark are the template's own CSS. The HTML is
self-contained, so nothing is fetched while it renders.
"""
from __future__ import annotations

import os
import subprocess
import time
from pathlib import Path

CANDIDATES = [
    "/apps/euglid/miniforge3/envs/weasyprint/bin/weasyprint",
    "/apps/euglid/miniconda3/envs/weasyprint/bin/weasyprint",
]
TIMEOUT = 240


class ReportPdfFailed(RuntimeError):
    """WeasyPrint is missing or did not finish."""


def binary() -> str | None:
    override = os.getenv("WEASYPRINT_BIN")
    if override:
        return override if os.path.isfile(override) else None
    return next((path for path in CANDIDATES if os.path.isfile(path)), None)


def version(executable: str) -> str:
    done = subprocess.run([executable, "--version"], capture_output=True, text=True, check=False)
    return done.stdout.strip().replace("version ", "") or "WeasyPrint"


def render(html: Path, pdf: Path) -> dict:
    """Writes `pdf` from `html` and says what made it."""
    executable = binary()
    if not executable:
        raise ReportPdfFailed("WeasyPrint is not installed on this host (the `weasyprint` conda env, or WEASYPRINT_BIN)")
    if pdf.suffix != ".pdf":
        raise ReportPdfFailed(f"not a PDF path: {pdf}")
    pdf.parent.mkdir(parents=True, exist_ok=True)
    partial = pdf.with_name(pdf.name + ".partial")
    started = time.monotonic()
    try:
        done = subprocess.run([executable, "--base-url", str(html.parent), str(html), str(partial)],
                              capture_output=True, text=True, check=False, timeout=TIMEOUT)
    except subprocess.TimeoutExpired as exc:
        partial.unlink(missing_ok=True)
        raise ReportPdfFailed(f"WeasyPrint did not finish in {TIMEOUT} s") from exc
    if done.returncode != 0 or not partial.is_file():
        partial.unlink(missing_ok=True)
        raise ReportPdfFailed(f"WeasyPrint failed: {done.stderr.strip()[-400:]}")
    partial.replace(pdf)
    return {"pdf_path": str(pdf), "bytes": pdf.stat().st_size, "tool": version(executable),
            "seconds": round(time.monotonic() - started, 2)}
