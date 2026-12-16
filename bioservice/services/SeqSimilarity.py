from Bio import SeqIO
from pathlib import Path
from tools.NCBIDatasets import *
from services.DatasetService import getProteinAccessions
from config import settings
import subprocess
import re
import os
import shutil
import threading


# Multiple artifact-only requests may overlap their network/download stages,
# but MMseqs2 search is CPU- and memory-intensive and already uses many threads.
# Serialize searches by default to avoid oversubscription. Large servers can
# opt into more with MMSEQS_MAX_CONCURRENT, normally paired with a lower
# MMSEQS_THREADS value per search.
_MMSEQS_MAX_CONCURRENT = max(1, int(os.getenv("MMSEQS_MAX_CONCURRENT", "1")))
_MMSEQS_SLOTS = threading.BoundedSemaphore(_MMSEQS_MAX_CONCURRENT)


def get_similarity_work_dir(accession):
    """
    Get the working directory for MMseqs2 intermediate files.

    Lives under the canonical ``settings.work_dir`` (i.e. ``data/work/mmseqs/``
    by default) so that the bioservice does NOT create its own sibling
    ``bioservice/mmseqs_work/`` tree when started from inside ``bioservice/``.

    Args:
        accession: Genome accession number

    Returns:
        Absolute path to working directory
    """
    work_dir = settings.work_dir / "mmseqs" / accession
    work_dir.mkdir(parents=True, exist_ok=True)
    return str(work_dir)


def get_similarity_tsv_path(accession, taxonomy=None):
    """Return the unified similarity TSV path for a genome.

    The file lives alongside the other per-genome artifacts at
    ``data/genomes/<taxonomy>/<accession>/similarity.tsv``.
    """
    # Import locally to avoid a circular import chain at module load time.
    from services.FileStorage import get_similarity_tsv_path as _unified_path

    path = _unified_path(accession, taxonomy)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path


def pick_canonical_isoforms(accession, work_dir="datasets", valid_chromosomes=None):
    """
    Extract canonical protein isoforms from protein FASTA file.
    Keeps one isoform per gene: annotated representative, then longest available.
    
    Args:
        accession: Genome accession number
        work_dir: Working directory containing the dataset
        
    Returns:
        Path to canonical protein FASTA file
    """
    from services.GFF3GeneStructures import iter_gene_structures
    allowed = set(getProteinAccessions(accession, work_dir)) if valid_chromosomes is None else None
    package = Path(work_dir) / "ncbi_dataset" / "data" / accession
    proteins = {r.id: r for r in SeqIO.parse(str(package / "protein.faa"), "fasta") if allowed is None or r.id in allowed}
    selected = {}
    for tx, _ in iter_gene_structures(str(package / "genomic.gff"), valid_seqids=valid_chromosomes):
        protein = proteins.get(tx.get("protein_accession"))
        if protein is None or tx.get("pseudo") or not tx.get("cds"):
            continue
        gene = tx.get("ncbi_gene_id") or tx["gene_gff_id"]
        rank = (bool(tx["is_representative"]), len(protein.seq), protein.id)
        if gene not in selected or rank > selected[gene][0]:
            selected[gene] = (rank, protein)
    if not selected:
        raise ValueError("No representative proteins available for similarity search")
    output = os.path.join(get_similarity_work_dir(accession), "protein_canon.faa")
    from collections import Counter
    multiplicity = Counter(record.id for _, record in selected.values())
    records = []
    for _, record in sorted(selected.values(), key=lambda item: item[1].id):
        if multiplicity[record.id] > 1:
            continue  # shared accession cannot identify a unique locus
        record.description = ""
        records.append(record)
    if not records:
        raise ValueError("No unambiguous representative proteins available for similarity search")
    SeqIO.write(records, output, "fasta")
    return output


def run_mmseqs2(accession, protein_fasta, progress_cb=None):
    """
    Run MMseqs2 similarity search pipeline.
    Creates database, runs search, and generates TSV output.
    Uses absolute paths to avoid os.chdir issues.
    
    Args:
        accession: Genome accession number
        protein_fasta: Path to protein FASTA file
        progress_cb: Optional callable(fraction: float, step: str) reporting
            which MMseqs2 phase is running. The all-vs-all `search` is a single
            blocking subprocess with no incremental output, so we can only
            bracket it with phase messages — but that's enough to tell an
            operator the run is alive and which (long) phase it's in.
        
    Returns:
        Path to raw TSV output file
    """
    work_dir = get_similarity_work_dir(accession)
    
    print(f"Running MMseqs2 in {work_dir}")
    
    # Use absolute paths for all file references
    db_name = os.path.join(work_dir, "protDB")
    aln_db_name = os.path.join(work_dir, "alnDB")
    tmp_dir = os.path.join(work_dir, "tmp")
    raw_tsv = os.path.join(work_dir, "self.tsv")
    
    os.makedirs(tmp_dir, exist_ok=True)

    # Threads default to all cores, which is optimal for the inline,
    # one-genome-at-a-time rake path. Set MMSEQS_THREADS to cap it when running
    # builds in parallel so concurrent searches don't oversubscribe the CPU and
    # cancel out the speedup.
    num_threads = int(os.getenv("MMSEQS_THREADS") or (os.cpu_count() or 1))

    # MMseqs2 sensitivity. The original hardcoded -s 7 is near the maximum (7.5)
    # and dominates wall-clock for vertebrate all-vs-all searches. MMseqs' own
    # default (5.7) is typically several times faster with little recall loss at
    # --min-seq-id 0.35. Override via MMSEQS_SENSITIVITY (set it to 7 to restore
    # the previous, slower-but-more-sensitive behaviour).
    sensitivity = os.getenv("MMSEQS_SENSITIVITY", "5.7")

    # Step 1: Create database
    print("Step 1: Creating MMseqs2 database...")
    if progress_cb:
        progress_cb(0.0, "MMseqs2: creating protein database")
    cmd = ["mmseqs", "createdb", protein_fasta, db_name]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise Exception(f"createdb failed: {result.stderr}")
    
    # Step 2: Run similarity search
    print(f"Step 2: Running similarity search with {num_threads} threads (-s {sensitivity})...")
    if progress_cb:
        progress_cb(0.15,
                    f"MMseqs2: all-vs-all search (-s {sensitivity}, {num_threads} threads, longest step)")
    cmd = [
        "mmseqs", "search", db_name, db_name, aln_db_name, tmp_dir,
        "--min-seq-id", "0.35", "-s", sensitivity, "-e", "1e-6",
        "--cov-mode", "0", "-c", "0.6",
        "--threads", str(num_threads), "-a",
        "--max-seqs", os.getenv("MMSEQS_MAX_SEQS", "300")
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise Exception(f"search failed: {result.stderr}")
    
    # Step 3: Convert alignments to TSV
    print("Step 3: Converting alignments to TSV format...")
    if progress_cb:
        progress_cb(0.85, "MMseqs2: converting alignments to TSV")
    cmd = [
        "mmseqs", "convertalis", db_name, db_name, aln_db_name, raw_tsv,
        "--format-output", "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,raw,qlen,tlen,qcov,tcov,bits,qaln,taln",
        "--format-mode", "4"
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise Exception(f"convertalis failed: {result.stderr}")
    
    print(f"MMseqs2 completed successfully. Output: {raw_tsv}")
    return raw_tsv


def filter_seq_similarity(raw_tsv_path, output_path):
    """
    Filter out self-matches from MMseqs2 output file.
    
    Args:
        raw_tsv_path: Path to raw MMseqs2 TSV file
        output_path: Path to write filtered TSV file
        
    Returns:
        Path to filtered TSV file
    """
    import csv
    temporary = output_path + ".tmp"
    count = 0
    try:
        with open(raw_tsv_path) as source, open(temporary, "w") as destination:
            reader = csv.DictReader(source, delimiter="\t")
            if not {"query", "target", "pident"}.issubset(reader.fieldnames or []):
                raise ValueError("MMseqs2 output is missing its header")
            writer = csv.DictWriter(destination, fieldnames=reader.fieldnames, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for row in reader:
                if row["query"] != row["target"]:
                    writer.writerow(row)
                    count += 1
        os.replace(temporary, output_path)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    print(f"Filtered {count} non-self matches → {output_path}")
    return output_path


def cleanup_mmseqs_files(accession):
    """
    Remove all MMseqs2 intermediate files and working directory.
    Keeps only the final filtered TSV file.
    
    Args:
        accession: Genome accession number
    """
    work_dir = get_similarity_work_dir(accession)
    
    if os.path.exists(work_dir):
        try:
            shutil.rmtree(work_dir)
            print(f"Cleaned up MMseqs2 working directory: {work_dir}")
        except Exception as e:
            print(f"Warning: Could not remove working directory: {e}")


def generate_similarity_data(accession, work_dir="datasets", output_tsv_path=None,
                             taxonomy=None, progress_cb=None, valid_chromosomes=None):
    """
    Complete pipeline to generate sequence similarity data for a genome.

    Steps:
    1. Pick canonical protein isoforms
    2. Run MMseqs2 similarity search
    3. Filter self-matches
    4. Move final TSV to output path
    5. Cleanup intermediate files

    Args:
        accession: Genome accession number
        work_dir: Working directory containing the dataset
        output_tsv_path: Optional explicit path for the final TSV file.
                         If None, the file is written to
                         ``data/genomes/<taxonomy>/<accession>/similarity.tsv``.
        taxonomy: Optional taxonomy group used to resolve the output path
                  when ``output_tsv_path`` is not provided.
        progress_cb: Optional callable(fraction: float, step: str) used to stream
            sub-progress (canonical isoforms -> MMseqs2 phases -> filtering).
            `fraction` is 0..1 within this step; the caller maps it onto the
            overall job percentage.

    Returns:
        Path to final filtered TSV file
    """
    try:
        print(f"\n=== Starting similarity analysis for {accession} ===")

        print("\nStep 1: Extracting canonical protein isoforms...")
        if progress_cb:
            progress_cb(0.0, "Similarity: extracting canonical protein isoforms")
        protein_fasta = pick_canonical_isoforms(accession, work_dir, valid_chromosomes=valid_chromosomes)

        print("\nStep 2: Running MMseqs2 similarity search...")
        # MMseqs2 occupies roughly the middle 70% of this step; bridge its
        # internal 0..1 phase fraction into 0.1..0.8 of the overall step.
        mm_cb = (lambda frac, step: progress_cb(0.1 + 0.7 * frac, step)) if progress_cb else None
        if progress_cb:
            progress_cb(0.1, "MMseqs2: waiting for an available search slot")
        with _MMSEQS_SLOTS:
            print(
                f"Acquired MMseqs2 search slot "
                f"(max concurrent: {_MMSEQS_MAX_CONCURRENT})"
            )
            raw_tsv = run_mmseqs2(accession, protein_fasta, progress_cb=mm_cb)

        print("\nStep 3: Filtering self-matches...")
        if progress_cb:
            progress_cb(0.85, "Similarity: filtering self-matches")
        final_tsv_path = output_tsv_path or get_similarity_tsv_path(accession, taxonomy)
        os.makedirs(os.path.dirname(final_tsv_path), exist_ok=True)
        filter_seq_similarity(raw_tsv, final_tsv_path)
        import json
        provenance = {
            "engine": "MMseqs2", "identity_method": "exact aligned residues (-a)",
            "protein_selection": "one representative protein per gene (GFF representative, then longest available)",
            "min_identity": 0.35, "min_coverage": 0.6, "coverage_mode": 0,
            "max_evalue": 1e-6, "sensitivity": float(os.getenv("MMSEQS_SENSITIVITY", "5.7")),
            "max_seqs": int(os.getenv("MMSEQS_MAX_SEQS", "300")),
        }
        Path(final_tsv_path + ".provenance.json").write_text(json.dumps(provenance))
        
        # Step 4: Cleanup
        print("\nStep 4: Cleaning up intermediate files...")
        cleanup_mmseqs_files(accession)
        
        print(f"\n=== Similarity analysis complete ===")
        print(f"Final TSV: {final_tsv_path}")
        
        return final_tsv_path
        
    except Exception as e:
        print(f"Error in similarity analysis: {e}")
        # Still try to cleanup even if there was an error
        try:
            cleanup_mmseqs_files(accession)
        except:
            pass
        raise e


def run_similarity_search(genome_fasta, output_tsv_path, accession):
    """
    Run similarity search and save results to specified output path.
    
    This is a wrapper function that adapts the generate_similarity_data pipeline
    to work with custom FASTA input and output paths (used by ref_annotations.py).
    
    Args:
        genome_fasta: Path to genome FASTA file (not used - we use protein.faa from dataset)
        output_tsv_path: Path where final TSV should be saved
        accession: Genome accession number
        
    Returns:
        bool: True if successful, False otherwise
    """
    try:
        # Run the standard similarity pipeline
        # Note: This uses the protein.faa from the downloaded NCBI dataset
        result_tsv = generate_similarity_data(accession, work_dir="datasets")
        
        # Move the result to the desired output path if different
        if result_tsv != output_tsv_path:
            import shutil
            os.makedirs(os.path.dirname(output_tsv_path), exist_ok=True)
            shutil.copy2(result_tsv, output_tsv_path)
            print(f"Copied similarity TSV to: {output_tsv_path}")
        
        return True
        
    except Exception as e:
        print(f"Similarity search failed: {e}")
        return False
