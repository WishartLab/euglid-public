#!/usr/bin/env python
"""Run the comparative pipeline against two real NCBI accessions.

Bypasses the FastAPI / Rails / Sidekiq stack and calls `comparative.run()`
directly so you can see progress logs on stdout and don't have to worry
about HTTP timeouts. The pipeline still respects the on-disk cache, so a
second run with the same pair returns instantly.

Usage:
    PATH=/opt/anaconda3/envs/euglid/bin:$PATH \
      /opt/anaconda3/envs/euglid/bin/python script/run_comparative.py \
        GCF_000001405.40 GCF_028858775.2
"""
from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from pipelines import comparative  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("target", help="Target genome accession (e.g. GCF_000001405.40)")
    ap.add_argument("query",  help="Query genome accession (e.g. GCF_028858775.2)")
    ap.add_argument("--force", action="store_true",
                    help="Rebuild even if a cached JSON exists")
    ap.add_argument("--keep-intermediates", action="store_true",
                    help="Leave FASTAs / PAF on disk under data/comparative_jobs/")
    ap.add_argument("--verbose", action="store_true",
                    help="DEBUG-level logging from minimap2 / datasets")
    args = ap.parse_args()

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
    )

    print(f"Running: {args.target} vs {args.query}", flush=True)
    print(f"Cache dir: {comparative.COMPARATIVE_JSON_DIR}", flush=True)
    print()

    result = comparative.run(
        args.target,
        args.query,
        force_rebuild=args.force,
        debug_keep_intermediates=args.keep_intermediates,
    )

    print()
    print(f"  cache_key:   {result.cache_key}")
    print(f"  cached:      {result.cached}")
    print(f"  duration:    {result.duration_seconds:.1f}s")
    print(f"  alignments:  {result.alignment_count:,}")
    print(f"  json:        {result.json_path}")
    print(f"  metadata:    {result.metadata_path}")
    print(f"  size:        {result.json_path.stat().st_size:,} bytes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
