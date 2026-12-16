"""Map tidy pipeline: bring a stored reference map to the eukaryote conventions.

Reference maps built before 5 October 2026 carry a GC skew plot and draw
protein-coding genes under "CDS - FWD" and "CDS - REV", both bacterial
conventions (review §1.3); the strand entries become "Protein-coding (+ strand)"
and "Protein-coding (− strand)". Their legends also list the families in the
order they turned up, in colours dealt out the same way, so one family's colour
differed from map to map. New builds and gene-record rewrites follow the
eukaryote rules and one shared legend (services/cgview_gene_features.py). This
pass applies the same rules to one map already on disk: it reads the file Rails
names, applies `tidy_map`, and writes it back atomically only if something
changed, so rerunning it is cheap and safe.
"""
from __future__ import annotations

import logging
import os

from schemas import TidyMapRequest, TidyMapResult
from services.FileStorage import load_cgview_json, shared_data_path, write_cgview_json_file
from services.cgview_gene_features import tidy_map

logger = logging.getLogger(__name__)


def run(req: TidyMapRequest) -> TidyMapResult:
    try:
        path = shared_data_path(req.cgview_json_path)
        if os.path.basename(path) not in ("cgview.json.gz", "cgview.json"):
            raise ValueError(f"{path} is not a cgview.json map")
        if not os.path.isfile(path):
            return TidyMapResult(job_id=req.job_id, success=False, accession=req.accession,
                                 missing=True, error=f"no map at {path}")

        cgview = load_cgview_json(req.accession, file_path=path)
        summary = tidy_map(cgview)
        if summary["changed"]:
            write_cgview_json_file(path, cgview)
        logger.info("[%s] %s map %s: skew plots -%d, tracks -%d, %d features relabelled, "
                    "%d legend colours, legend %s -> %s",
                    req.job_id, req.accession, "tidied" if summary["changed"] else "already tidy",
                    summary["plots_removed"], summary["tracks_removed"], summary["features_relabelled"],
                    summary["legend_recoloured"], summary["legend_before"], summary["legend_after"])
        return TidyMapResult(job_id=req.job_id, success=True, accession=req.accession, **summary)
    except Exception as exc:
        logger.exception("Map tidy failed for %s", req.accession)
        return TidyMapResult(job_id=req.job_id, success=False, accession=req.accession,
                             error=f"{type(exc).__name__}: {exc}")
