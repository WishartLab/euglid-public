"""Gene link-out backfill pipeline.

The gene-record pass now keeps three identifiers from NCBI's gene reports that
the GFF3 Dbxref often lacks: the nomenclature authority's ID (SGD for yeast),
Ensembl's gene ID and membership of an NCBI Ortholog group
(`services.gene_records.report_xrefs`). Genomes refreshed before that have
none of them. This pass re-reads only the gene reports for one genome's GeneIDs
and returns the identifiers inline for Rails to merge into `genes.xrefs`: no
package download, no UniProt or UniParc, nothing under `data/genomes/`.
"""
from __future__ import annotations

import logging
import shutil
import uuid
from collections import Counter
from pathlib import Path

from config import settings
from schemas import GeneXrefsRequest, GeneXrefsResult
from services.gene_records import report_xrefs
from tools.NCBIDatasets import fetch_gene_reports

logger = logging.getLogger(__name__)


def run(req: GeneXrefsRequest) -> GeneXrefsResult:
    job_id = req.job_id
    accession = req.accession
    gene_ids = [str(g) for g in dict.fromkeys(req.gene_ids) if str(g).strip()]
    work_dir = Path(settings.work_dir) / "gene_xrefs" / f"{accession}-{uuid.uuid4().hex[:8]}"
    try:
        reports = fetch_gene_reports(gene_ids, str(work_dir)) if gene_ids else {}
        xrefs = {}
        authorities: Counter = Counter()
        for gene_id in gene_ids:
            found = report_xrefs(reports.get(gene_id) or {}, gene_id)
            if not found:
                continue
            xrefs[gene_id] = found
            authority = ((reports[gene_id].get("nomenclature_authority") or {}).get("authority"))
            if authority and authority in found:
                authorities[str(authority)] += 1
        stats = {
            "requested": len(gene_ids),
            "reports": len(reports),
            "genes_with_xrefs": len(xrefs),
            "ensembl": sum(1 for x in xrefs.values() if "Ensembl" in x),
            "ncbi_ortholog": sum(1 for x in xrefs.values() if "NCBI Ortholog" in x),
            "authorities": dict(authorities.most_common()),
        }
        logger.info("[%s] %s gene xrefs: %d of %d GeneIDs (%d reports), Ensembl %d, NCBI Ortholog %d, %s",
                    job_id, accession, len(xrefs), len(gene_ids), len(reports),
                    stats["ensembl"], stats["ncbi_ortholog"], stats["authorities"])
        return GeneXrefsResult(job_id=job_id, success=True, accession=accession, xrefs=xrefs, stats=stats)
    except Exception as exc:
        logger.exception("Gene-xref pass failed for %s", accession)
        return GeneXrefsResult(job_id=job_id, success=False, accession=accession,
                               error=f"{type(exc).__name__}: {exc}")
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)
