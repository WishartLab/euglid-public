"""VCF file processing pipeline.

Wraps the legacy VCFileProcessor: normalizes/indexes the VCF, builds a manifest,
a default subset, and (optionally) a CGView JSON view. Returns paths to the
resulting artifacts.
"""
from __future__ import annotations

import logging
from pathlib import Path

from clients import rails_client
from config import settings
from schemas import PipelineResult, VcfProcessRequest
from services.VCFileParser import VCFileProcessor

logger = logging.getLogger(__name__)


def _progress(job_id: str, progress: int, step: str) -> None:
    logger.info("[%s] %d%% %s", job_id, progress, step)
    rails_client.update_progress(job_id, progress, step)


def run(req: VcfProcessRequest) -> PipelineResult:
    job_id = req.job_id
    vcf_path = Path(req.vcf_file_path)

    if not vcf_path.exists():
        return PipelineResult(
            job_id=job_id, success=False,
            error=f"VCF file not found: {vcf_path}",
        )

    artifacts: dict[str, str] = {}

    try:
        _progress(job_id, 5, "Starting VCF processing")
        # Pass the configured GRCh38 reference so `bcftools norm -f` left-aligns
        # indels. If the FASTA isn't provisioned on this server yet, the parser
        # logs and falls back to multi-allelic splitting only.
        ref = str(settings.reference_fasta_path) if settings.reference_fasta_path else None
        processor = VCFileProcessor(str(vcf_path), ref_path=ref)

        _progress(job_id, 20, "Normalizing and indexing VCF")
        processor.normalize_and_index_vcf()

        _progress(job_id, 50, "Building variant manifest")
        processor.build_manifest()

        _progress(job_id, 75, "Building default variant subset")
        processor.build_default_subset()

        _progress(job_id, 85, "Building variant table")
        processor.build_table()

        # NOTE: The C++ CGView generator (parse_records_using_bcftools +
        # generate_cgview_json_cpp -> tools/cgview_gen) used to run here. It is
        # retired to legacy: the significance-based manifest/subset/density
        # artifacts built above are what the variant UI consumes, and nothing
        # reads the C++ cgview_json output. The binary, the .cpp source, and the
        # VCFileProcessor methods are kept under tools/ for reference only and
        # are intentionally no longer invoked in the live pipeline.

        try:
            v1_paths = processor.outpaths_v1() if hasattr(processor, "outpaths_v1") else {}
            for k, v in (v1_paths or {}).items():
                artifacts[f"v1_{k}"] = str(v)
        except Exception:
            pass

        _progress(job_id, 99, "Cleaning up uploaded VCF")
        try:
            if vcf_path.exists():
                vcf_path.unlink()
        except Exception as exc:
            logger.warning("[%s] cleanup failed: %s", job_id, exc)

        return PipelineResult(
            job_id=job_id,
            success=True,
            artifacts=artifacts,
        )

    except Exception as exc:
        logger.exception("[%s] vcf pipeline failed", job_id)
        return PipelineResult(job_id=job_id, success=False, error=str(exc))
