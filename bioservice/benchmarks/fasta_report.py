"""Local, bounded benchmark; no Rails calls, downloads or production jobs.

Run from bioservice/: python benchmarks/fasta_report.py --fasta ../public/files/GCA_000149845.2_SJ5_genomic.fna
The annotation fixture is one synthetic span per FASTA record, NOT a biological
annotation accuracy benchmark. All generated files live in a temporary directory.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import os
from pathlib import Path
import platform
import resource
import shutil
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipelines import comparative
from services.assembly_scan import scan_assembly, fingerprint
from services.ComparativeJson import atomic_write_json
from services.run_receipt import sha256_file
from tools.minimap2 import minimap2_version
from tools.sourmash import run_sourmash_sketch, run_sourmash_search_many


def comparison(arguments):
    comparative._progress = lambda *a, **kw: None
    start = time.perf_counter()
    result = comparative.run_submission_comparison(**arguments)
    elapsed = time.perf_counter() - start
    return {"seconds": elapsed, "cached": result.cached,
            "self_lifetime_peak_rss_kib": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "child_lifetime_peak_rss_kib": resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss}


def timed(fn):
    start = time.perf_counter()
    value = fn()
    return value, time.perf_counter() - start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', type=Path, required=True)
    args = parser.parse_args()
    fasta = args.fasta.resolve()
    output = {"input": str(fasta), "input_sha256": sha256_file(fasta),
              "platform": platform.platform(), "python": platform.python_version(),
              "minimap2": minimap2_version(), "threads": int(os.getenv('MINIMAP2_THREADS', '4')),
              "cache_note": "Empty artifact cache / warm artifact cache. OS page cache uncontrolled; no privileged cache drop.",
              "annotation": "one synthetic noncoding span per sequence; miniprot and real annotation export not measured"}
    with tempfile.TemporaryDirectory(prefix='euglid-report-benchmark-') as temp:
        root = Path(temp)
        scan, seconds = timed(lambda: scan_assembly(fasta))
        output['scan_seconds'] = [seconds]
        for _ in range(2):
            _, seconds = timed(lambda: scan_assembly(fasta))
            output['scan_seconds'].append(seconds)
        output['statistics'] = scan['statistics']
        genes = root / 'genes.jsonl'
        genes.write_text('\n'.join(json.dumps({'id': i+1, 'name': f'benchmark_span_{i+1}',
            'contig': name, 'start': 1, 'stop': min(length, 100), 'strand': 1})
            for i, (name, length) in enumerate(scan['contigs'].items())))
        def arguments(name):
            directory = root / name
            directory.mkdir()
            atomic_write_json(directory / 'assembly.scan.json', scan)
            return dict(reference_accession='GCA_000149845.2', upload_fasta_path=str(fasta),
                reference_fasta_path=str(fasta), reference_genes_path=str(genes),
                out_dir=str(directory), job_id=name)
        output['comparisons'] = []
        for name in ['first', 'repeat']:
            kw = arguments(name)
            cold = comparison(kw)
            receipt = json.loads((root / name / 'run.receipt.json').read_text())
            cold['stages'] = receipt['stages']
            cold['artifact_bytes'] = sum(p.stat().st_size for p in (root / name).iterdir() if p.is_file())
            output['comparisons'].append({'fresh': cold, 'result_cache': comparison(kw)})
        jobs = [arguments(f'concurrent-{i}') for i in range(2)]
        start = time.perf_counter()
        with ProcessPoolExecutor(max_workers=2) as pool:
            output['concurrent'] = list(pool.map(comparison, jobs))
        output['concurrent_pair_seconds'] = time.perf_counter() - start
        # Evaluate reference indexing separately, including build, byte-level
        # checksum validation and storage; never populate a production cache.
        index = root / 'reference.mmi'
        def command(argv, name):
            metrics = root / f'{name}.time'
            subprocess.run(['/usr/bin/time', '-f', '%e %U %S %M', '-o', str(metrics), *argv],
                           check=True, capture_output=True, text=True)
            wall, user, system, rss = metrics.read_text().split()
            return {'wall_seconds': float(wall), 'user_seconds': float(user),
                    'system_seconds': float(system), 'peak_rss_kib': int(rss)}
        output['index_build'] = command(['minimap2', '-x', 'asm10', '-t', str(output['threads']), '-d', str(index), str(fasta)], 'index')
        output['index_bytes'] = index.stat().st_size
        _, output['reference_checksum_validation_seconds'] = timed(lambda: sha256_file(fasta))
        _, output['index_checksum_validation_seconds'] = timed(lambda: sha256_file(index))
        output['indexed_alignments'] = [command(['minimap2', '-x', 'asm10', '-t', str(output['threads']), '-c', '--eqx', '--secondary=no',
                                      '-o', str(root / f'indexed-{i}.paf'), str(index), str(fasta)], f'indexed-{i}') for i in range(2)]
        # Sketch + exhaustive scoring of two local signatures: this measures
        # fixed and per-batch costs, not the production catalogue's runtime.
        copied = root / 'query.fa'; shutil.copyfile(fasta, copied)
        sig, output['sourmash_sketch_seconds'] = timed(lambda: run_sourmash_sketch(copied, ksize=31, scaled=1000))
        other = root / 'identical-reference.sig'; shutil.copyfile(sig, other)
        _, output['sourmash_two_reference_seconds'] = timed(lambda: run_sourmash_search_many(sig, [sig, str(other)]))
        # Sparse upload access: include index creation. No compression conversion
        # is needed for this fixture; general gzip inputs require normalization.
        import pysam
        _, output['fai_build_seconds'] = timed(lambda: pysam.faidx(str(copied)))
        def fetch():
            with pysam.FastaFile(str(copied)) as indexed:
                return [indexed.fetch(name, 0, min(100, length)) for name, length in scan['contigs'].items()]
        _, output['indexed_32_spans_seconds'] = timed(fetch)
        output['fai_bytes'] = Path(str(copied) + '.fai').stat().st_size
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
