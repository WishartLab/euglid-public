"""
File storage utilities for compressed CGView JSON files.
Handles gzip compression/decompression and file path management.
"""
import gzip
import json
import os
import subprocess
from typing import Dict, Optional, Tuple
from pyfaidx import Fasta

from config import settings


# Base directory for CGView JSON examples (read-only sample files). Lives
# under the canonical top-level data dir, NOT relative to this file —
# otherwise the bioservice ends up with its own duplicate `bioservice/data/`
# tree. All path constants below derive from `settings` (config.py) which
# anchors at the Rails root by default and is overridable via env vars.
CGVIEW_DATA_DIR = str(settings.data_dir / "cgview_data")

# Base directory for genome data. Every per-genome artifact (cgview.json.gz,
# genome.sig, similarity.tsv, similarity.json, ...) lives under
# <GENOME_DATA_DIR>/<taxonomy_group>/<accession>/ so all outputs for a given
# genome are colocated. Mirrors the layout used by the legacy euklid project.
GENOME_DATA_DIR = str(settings.genomes_dir)

# Legacy per-type buckets. Kept only as a fallback when resolving older data.
# NEW writes should always go through get_genome_data_dir(accession, taxonomy).
SIMILARITY_DATA_DIR = str(settings.data_dir / "similarity_data")


# Known taxonomy group directory names (colocated genome artifacts).
TAXONOMY_GROUPS = (
    "bird",
    "cetartiodactyla",
    "fish",
    "fungi",
    "insects",
    "other",
    "other_invertebrates",
    "other_mammals",
    "other_vertebrates",
    "plants",
    "primates",
    "rodents",
)


def resolve_taxonomy_group(tax: Optional[Dict[str, Optional[str]]]) -> str:
    """Map a parsed taxonomy dict (kingdom/phylum/class/order) to a directory
    name under ``data/genomes/<group>/``. Falls back to ``"other"`` when
    nothing matches. Case-insensitive.
    """
    if not tax:
        return "other"

    def norm(key: str) -> str:
        value = tax.get(key) or ""
        return value.strip().lower()

    kingdom = norm("kingdom")
    phylum = norm("phylum")
    klass = norm("class_name") or norm("class")
    order = norm("order_name") or norm("order")

    if kingdom == "fungi":
        return "fungi"
    if kingdom == "viridiplantae":
        return "plants"
    if klass == "insecta":
        return "insects"
    if klass == "aves":
        return "bird"
    if order == "primates":
        return "primates"
    if order == "rodentia":
        return "rodents"
    if order in ("artiodactyla", "cetartiodactyla"):
        return "cetartiodactyla"
    if klass == "mammalia":
        return "other_mammals"
    if klass in ("actinopterygii", "chondrichthyes", "sarcopterygii"):
        return "fish"
    if phylum == "chordata":
        return "other_vertebrates"
    if kingdom == "metazoa":
        return "other_invertebrates"
    return "other"


def get_cgview_file_path(accession: str, taxonomy: Optional[str] = None) -> str:
    """
    Get the file path for a CGView JSON file.
    
    Args:
        accession: Genome accession number
        taxonomy: Optional taxonomy group (e.g., 'bird', 'fungi', 'fish')
        
    Returns:
        Absolute path to the cgview.json.gz file
    """
    # Use new taxonomy-based structure
    genome_dir = get_genome_data_dir(accession, taxonomy)
    return os.path.join(genome_dir, "cgview.json.gz")


def save_cgview_json(accession: str, cgview_data: Dict, taxonomy: Optional[str] = None) -> str:
    """
    Save CGView JSON data to a gzip-compressed file.
    
    Args:
        accession: Genome accession number
        cgview_data: CGView JSON data (dict)
        taxonomy: Optional taxonomy group (e.g., 'bird', 'fungi', 'fish')
        
    Returns:
        File path where data was saved
        
    Raises:
        Exception: If file write fails
    """
    # Get genome directory and ensure it exists
    genome_dir = get_genome_data_dir(accession, taxonomy)
    os.makedirs(genome_dir, exist_ok=True)
    
    file_path = get_cgview_file_path(accession, taxonomy)
    try:
        write_cgview_json_file(file_path, cgview_data)
        print(f"Saved compressed CGView JSON to {file_path}")
        return file_path
    except Exception as e:
        print(f"Error saving CGView JSON for {accession}: {e}")
        raise e


def write_cgview_json_file(file_path: str, cgview_data: Dict) -> None:
    """Write a map to `file_path`, gzip-compressed when the name ends in .gz.

    The JSON goes to a sibling first and is renamed over the original.
    os.replace is atomic within a filesystem, so a crash, a full disk or a
    killed worker leaves the map that was there rather than a truncated one.
    This matters most where it is least visible: rewriting an existing map in
    place (the gene-feature pass, `tidy_map`) on a 27 MB human genome.
    """
    tmp_path = f"{file_path}.tmp"
    json_str = json.dumps(cgview_data)
    try:
        if file_path.endswith('.gz'):
            with gzip.open(tmp_path, 'wt', encoding='utf-8') as f:
                f.write(json_str)
        else:
            with open(tmp_path, 'w', encoding='utf-8') as f:
                f.write(json_str)
        os.replace(tmp_path, file_path)
    except Exception:
        try:
            os.remove(tmp_path)
        except OSError:
            pass
        raise


def shared_data_path(raw: str) -> str:
    """`raw` resolved, or ValueError unless it lies under the shared data or
    genomes directory: a path Rails hands over is one this service may write."""
    from pathlib import Path
    path = Path(raw).resolve()
    roots = [settings.data_dir.resolve(), settings.genomes_dir.resolve()]
    if not any(path.is_relative_to(root) for root in roots):
        raise ValueError(f"{raw} is not under shared data storage")
    return str(path)


def load_cgview_json(accession: str, file_path: Optional[str] = None, is_example: bool = False) -> Optional[Dict]:
    """
    Load CGView JSON data from a file (supports both gzip-compressed and plain JSON).
    
    Args:
        accession: Genome accession number
        file_path: Optional explicit file path. If not provided, uses default cgview_data directory.
        is_example: Whether to look in the examples directory
        
    Returns:
        CGView JSON data (dict) or None if file not found
        
    Raises:
        Exception: If file exists but cannot be read/decompressed
    """
    # Use provided path or fall back to default cgview_data directory
    if is_example and accession and not file_path:
        file_path = os.path.join(CGVIEW_DATA_DIR, "examples", f"file_{accession}.json")

        
    if file_path is None:
        file_path = get_cgview_file_path(accession)
    
    if not os.path.exists(file_path):
        print(f"CGView JSON file not found: {file_path}")
        return None
    
    try:
        # Check if file is gzipped by extension or by reading magic bytes
        is_gzipped = file_path.endswith('.gz')
        
        if not is_gzipped:
            # Try to detect gzip by magic bytes
            with open(file_path, 'rb') as f:
                magic = f.read(2)
                is_gzipped = magic == b'\x1f\x8b'
        
        if is_gzipped:
            with gzip.open(file_path, 'rt', encoding='utf-8') as f:
                json_str = f.read()
                return json.loads(json_str)
        else:
            # Handle uncompressed JSON files
            with open(file_path, 'r', encoding='utf-8') as f:
                json_str = f.read()
                return json.loads(json_str)
            
    except Exception as e:
        print(f"Error loading CGView JSON for {accession} from {file_path}: {e}")
        raise e


def delete_cgview_file(accession: str, taxonomy: Optional[str] = None) -> bool:
    """
    Delete CGView JSON file for a genome.
    
    Args:
        accession: Genome accession number
        taxonomy: Optional taxonomy group (e.g., 'bird', 'fungi', 'fish')
        
    Returns:
        True if file was deleted, False if file didn't exist
    """
    file_path = get_cgview_file_path(accession, taxonomy)
    
    if os.path.exists(file_path):
        try:
            os.remove(file_path)
            print(f"Deleted CGView JSON file: {file_path}")
            return True
        except Exception as e:
            print(f"Error deleting CGView JSON file: {e}")
            raise e
    
    return False


# Alias for consistency
delete_cgview_json = delete_cgview_file


def delete_similarity_data(accession: str, taxonomy: Optional[str] = None) -> bool:
    """Delete the similarity TSV/JSON files for a genome (new + legacy paths)."""
    removed = False
    candidates = [
        get_similarity_tsv_path(accession, taxonomy),
        get_similarity_json_path(accession, taxonomy),
        os.path.join(SIMILARITY_DATA_DIR, f"{accession}_similarity.tsv"),
        os.path.join(SIMILARITY_DATA_DIR, f"{accession}.tsv"),
    ]
    for file_path in candidates:
        if os.path.exists(file_path):
            try:
                os.remove(file_path)
                print(f"Deleted similarity file: {file_path}")
                removed = True
            except Exception as e:
                print(f"Error deleting similarity file {file_path}: {e}")
    return removed


def get_similarity_tsv_path(accession: str, taxonomy: Optional[str] = None) -> str:
    """Return the unified ``similarity.tsv`` path inside the genome directory."""
    genome_dir = get_genome_data_dir(accession, taxonomy)
    return os.path.join(genome_dir, "similarity.tsv")


def get_similarity_json_path(accession: str, taxonomy: Optional[str] = None) -> str:
    """Return the unified ``similarity.json`` path inside the genome directory."""
    genome_dir = get_genome_data_dir(accession, taxonomy)
    return os.path.join(genome_dir, "similarity.json")


def get_sourmash_signature_path(accession: str, taxonomy: Optional[str] = None) -> str:
    """Return the unified ``genome.sig`` path inside the genome directory."""
    genome_dir = get_genome_data_dir(accession, taxonomy)
    return os.path.join(genome_dir, "genome.sig")


def get_genome_data_dir(accession: str, taxonomy: Optional[str] = None) -> str:
    """
    Get the directory path for a genome's data files.
    
    Args:
        accession: Genome accession number
        taxonomy: Optional taxonomy group (e.g., 'bird', 'fungi', 'fish')
        
    Returns:
        Absolute path to the genome data directory
    """
    if taxonomy:
        return os.path.join(GENOME_DATA_DIR, taxonomy, accession)
    
    # Fallback: search for the accession in all taxonomy directories.
    for tax in TAXONOMY_GROUPS:
        genome_dir = os.path.join(GENOME_DATA_DIR, tax, accession)
        if os.path.exists(genome_dir):
            return genome_dir

    # If not found, return default path (may not exist). "other" is the
    # safe default group used by resolve_taxonomy_group() for unclassified
    # genomes.
    return os.path.join(GENOME_DATA_DIR, "other", accession)


def file_exists(accession: str = None, file_path: str = None, taxonomy: Optional[str] = None) -> bool:
    """
    Check if a file exists.
    
    Args:
        accession: Genome accession number (used to construct cgview path if file_path not provided)
        file_path: Explicit file path to check
        taxonomy: Optional taxonomy group (e.g., 'bird', 'fungi', 'fish')
        
    Returns:
        True if file exists, False otherwise
    """
    if file_path:
        return os.path.exists(file_path)
    elif accession:
        file_path = get_cgview_file_path(accession, taxonomy)
        return os.path.exists(file_path)
    return False


def get_file_size(accession: str, taxonomy: Optional[str] = None) -> Optional[int]:
    """
    Get the size of the compressed CGView JSON file in bytes.
    
    Args:
        accession: Genome accession number
        taxonomy: Optional taxonomy group (e.g., 'bird', 'fungi', 'fish')
        
    Returns:
        File size in bytes, or None if file doesn't exist
    """
    file_path = get_cgview_file_path(accession, taxonomy)
    
    if os.path.exists(file_path):
        return os.path.getsize(file_path)
    
    return None

def get_example_cgview_json(example_name: str) -> Optional[Dict]:
    """
    Load example CGView JSON data from the examples directory.
    
    Args:
        example_name: Name of the example file (without extension)
    Returns:
        CGView JSON data (dict) or None if file not found
    """
    example_file_path = os.path.join(CGVIEW_DATA_DIR, "examples", f"file_{example_name}.json")
    
    if not os.path.exists(example_file_path):
        print(f"Example CGView JSON file not found: {example_file_path}")
        return None
    
    try:
        if not example_file_path.endswith('.gz'):
            with open(example_file_path, 'r', encoding='utf-8') as f:
                json_str = f.read()
                return json.loads(json_str)
        else:
            with gzip.open(example_file_path, 'rt', encoding='utf-8') as f:
                json_str = f.read()
                return json.loads(json_str)
            
    except Exception as e:
        print(f"Error loading example CGView JSON from {example_file_path}: {e}")
        raise e


def create_faidx_file(fasta_path: str) -> None:
    """
    Create a FASTA index (.fai) file for the given FASTA file using samtools.
    
    Args:
        fasta_path: Path to the FASTA file
    """
    
    Fasta(fasta_path)  # This will create the .fai file if it doesn't exist
    faidx_path = fasta_path + ".fai"
    
    return faidx_path

if __name__ == "__main__":
    path = "data/uploads/job_059827849ab4/genome.fasta"
    create_faidx_file(path)