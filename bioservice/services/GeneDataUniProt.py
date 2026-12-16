"""
Hybrid gene data collection: NCBI Datasets + UniProt enrichment.

This module combines NCBI Datasets API (primary source) with UniProt enrichment:
- NCBI provides: gene IDs, symbols, locus tags, transcript/protein accessions, 
  sequences, chromosome locations, and basic descriptions
- UniProt enriches: detailed protein names, functions, GO terms, domains, 
  pathways, catalytic activities, and other protein-specific annotations

Pipeline flow:
1. Fetch gene and product summaries from NCBI Datasets API
2. Load sequences from NCBI FASTA files (transcript + protein)
3. Fetch organism taxonomy ID for UniProt queries
4. Query UniProt for all proteins of the organism
5. Match UniProt data to genes by RefSeq protein accessions
6. Calculate protein properties (weight, pI, composition)
7. Merge NCBI + UniProt data, using both descriptions
8. Build comprehensive gene records with all enrichments
"""

import os
import json
from Bio import SeqIO
from tools.NCBIDatasets import extractGeneIDs, fetchGeneSummaries, fetchProductSummaries
from tools.UniProtService import fetch_uniprot_by_organism, parse_uniprot_entry
from services.ProteinCalculations import (
    calculateWeight, calculateIsoelectricPoint,
    getUVAbsorbance, getGCContent, getGCskew
)
# Note: getCysMet / getTryptophanTyrosine are intentionally NOT imported here.
# Cys/Met/Trp/Tyr composition ratios are recomputed in Postgres SQL by
# `PipelineArtifactIngester#recompute_protein_ratios!` directly from the
# persisted `genes.protein_sequence` column, so neither Python nor Ruby ever
# scans the protein string in application memory just to count residues.
from services.CGViewTemplate import setLegendItems


def getGenomeSummary(accession, cgviewJSON, work_dir="datasets"):
    """
    Get genome summary from NCBI dataset and extract organism taxonomy ID.
    This is the primary function for processing genome metadata, replacing
    the old NCBI-only approach with taxonomy ID extraction for UniProt queries.
    
    Args:
        accession: Genome accession number
        cgviewJSON: CGView JSON object
        work_dir: Working directory containing the dataset
        
    Returns:
        Tuple of (genomeSummary dict, cgviewJSON, organism_id)
    """
    import subprocess

    organism_id = None
    try:
        cmd = ["datasets", "summary", "genome", "accession", accession]
        ncbi_api_key = os.getenv("NCBI_API_KEY", "")
        if ncbi_api_key and ncbi_api_key != "your_ncbi_api_key":
            cmd.extend(["--api-key", ncbi_api_key])
        
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
        if result.returncode == 0:
            summary_data = json.loads(result.stdout)
            if "reports" in summary_data and len(summary_data["reports"]) > 0:
                report = summary_data["reports"][0]
                tax_id = report.get("organism", {}).get("tax_id")
                if tax_id:
                    organism_id = int(tax_id)
                    organism_name = report.get("organism", {}).get("organism_name", "Unknown")
                    print(f"Extracted organism taxonomy ID from NCBI API: {organism_id} ({organism_name})")
    except Exception as e:
        print(f"Warning: Could not fetch tax_id from NCBI API: {e}")
    
    # Then, read assembly metadata from downloaded files
    summary_path = os.path.join(work_dir, "ncbi_dataset", "data", "assembly_data_report.jsonl")
    with open(summary_path, 'r') as summaryFile:
        summary = json.load(summaryFile)

    assemblyName = summary["assemblyInfo"]["assemblyName"]
    pairedAccession = summary["pairedAccession"]
    genomeName = summary["organism"]["organismName"]
    
    # Use organism_id from API (preferred) or fallback to file (rarely has it)
    if not organism_id:
        organism_id = summary["organism"].get("tax_id")
        if organism_id:
            organism_id = int(organism_id)
            print(f"Extracted organism taxonomy ID from assembly file: {organism_id} ({genomeName})")
        else:
            print(f"Warning: No taxonomy ID found for {accession}")
    
    seqLength = int(summary["assemblyStats"]["totalSequenceLength"])
    chromosomes = summary["assemblyStats"]["totalNumberOfChromosomes"]
    genes = summary["annotationInfo"]["stats"]["geneCounts"].get("total", 0)
    proteinCoding = summary["annotationInfo"]["stats"]["geneCounts"].get("proteinCoding", 0)
    nonCoding = summary["annotationInfo"]["stats"]["geneCounts"].get("nonCoding", 0)
    pseudogenes = summary["annotationInfo"]["stats"]["geneCounts"].get("pseudogene", 0)
    otherGenes = summary["annotationInfo"]["stats"]["geneCounts"].get("otherGenes", 0)

    genomeSummary = {
        "genome_summary": {
            "paired_accession": pairedAccession,
            "assembly_name": assemblyName,
            "genome_name": genomeName,
            "organism_id": organism_id,
            "sequence_length": seqLength,
            "chromosome_count": chromosomes,
            "genes": genes,
            "protein_coding": proteinCoding,
            "non_coding": nonCoding,
            "pseudogenes": pseudogenes,
            "other_genes": otherGenes
        }
    }

    cgviewJSON['cgview']['name'] = genomeName
    cgviewJSON['cgview']['captions'][0]['name'] = genomeName

    return genomeSummary, cgviewJSON, organism_id





def extract_genes_from_gff(accession, work_dir):
    """
    Extract basic gene location information from NCBI GFF file.
    This gives us chromosome locations for CGView features.
    
    Returns:
        List of dicts with: chr_accession, start, stop, orientation, 
        gene_type, locus_tag, symbol, gene_id, product_name
    """
    gff_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "genomic.gff")
    
    if not os.path.exists(gff_path):
        raise FileNotFoundError(f"GFF file not found at {gff_path}")
    
    genes = []
    gene_features = {}  # Store gene features by ID for linking with CDS
    
    print(f"Parsing GFF file: {gff_path}")
    
    with open(gff_path, 'r') as gff_file:
        for line in gff_file:
            if line.startswith('#'):
                continue
            
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            
            chr_accession = parts[0]
            feature_type = parts[2]
            start = int(parts[3])
            stop = int(parts[4])
            strand = parts[6]
            attributes = parts[8]
            
            # Parse attributes
            attrs = {}
            for attr in attributes.split(';'):
                if '=' in attr:
                    key, value = attr.split('=', 1)
                    attrs[key] = value
            
            # Store gene features for reference
            if feature_type == 'gene':
                gene_id = attrs.get('gene_id') or attrs.get('ID')
                if gene_id:
                    gene_features[gene_id] = {
                        'locus_tag': attrs.get('locus_tag'),
                        'symbol': attrs.get('gene'),
                        'gene_id': gene_id,
                        'description': attrs.get('Name') or attrs.get('gene')
                    }
            
            # Process CDS, rRNA, tRNA, etc.
            if feature_type in ['CDS', 'rRNA', 'tRNA', 'ncRNA', 'tmRNA']:
                gene_type = 'PROTEIN_CODING' if feature_type == 'CDS' else feature_type.upper()
                
                # Get gene info
                locus_tag = attrs.get('locus_tag')
                symbol = attrs.get('gene')
                gene_id = attrs.get('gene_id') or attrs.get('Parent')
                product_name = attrs.get('product', 'Unknown')
                protein_id = attrs.get('protein_id') if feature_type == 'CDS' else None
                transcript_id = attrs.get('transcript_id')
                
                # Link to gene features if available
                if gene_id and gene_id in gene_features:
                    gene_info = gene_features[gene_id]
                    if not locus_tag:
                        locus_tag = gene_info.get('locus_tag')
                    if not symbol:
                        symbol = gene_info.get('symbol')
                
                genes.append({
                    'chr_accession': chr_accession,
                    'start': start,
                    'stop': stop,
                    'orientation': 'plus' if strand == '+' else 'minus',
                    'gene_type': gene_type,
                    'locus_tag': locus_tag,
                    'symbol': symbol,
                    'gene_id': gene_id,
                    'protein_id': protein_id,
                    'transcript_id': transcript_id,
                    'product_name': product_name
                })
    
    print(f"Extracted {len(genes)} gene features from GFF")
    return genes


def get_sequences_from_fasta(accession, work_dir):
    """
    Load RNA and protein sequences from NCBI FASTA files.
    Returns indexed dictionaries for fast lookup.
    """
    rna_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "rna.fna")
    protein_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "protein.faa")
    
    rna_sequences = {}
    protein_sequences = {}
    
    if os.path.exists(rna_path):
        print(f"Loading RNA sequences from {rna_path}")
        rna_fasta = SeqIO.index(rna_path, "fasta")
        rna_sequences = {record_id: str(rna_fasta[record_id].seq) for record_id in rna_fasta}
        print(f"Loaded {len(rna_sequences)} RNA sequences")
    
    if os.path.exists(protein_path):
        print(f"Loading protein sequences from {protein_path}")
        protein_fasta = SeqIO.index(protein_path, "fasta")
        protein_sequences = {record_id: str(protein_fasta[record_id].seq) for record_id in protein_fasta}
        print(f"Loaded {len(protein_sequences)} protein sequences")
    
    return rna_sequences, protein_sequences


def fetch_transcript_accessions(gene_ids, work_dir):
    """
    Fetch transcript accessions from NCBI product API.
    This is needed because GFF files don't contain transcript IDs for protein-coding genes.
    
    Args:
        gene_ids: List of NCBI gene IDs (can include non-numeric IDs from GFF)
        work_dir: Working directory
        
    Returns:
        Dict mapping protein_accession -> transcript_accession
    """
    import subprocess

    if not gene_ids:
        return {}

    numeric_gene_ids = []
    for gid in gene_ids:
        if gid and str(gid).isdigit():
            numeric_gene_ids.append(str(gid))
    
    if not numeric_gene_ids:
        print("Warning: No numeric gene IDs found for transcript fetching")
        return {}
    
    print(f"Fetching transcript accessions for {len(numeric_gene_ids)} genes from NCBI...")
    
    # Build command
    cmd = ["datasets", "summary", "gene", "gene-id"] + numeric_gene_ids + [
        "--report", "product",
        "--as-json-lines"
    ]
    
    ncbi_api_key = getattr(settings, 'NCBI_API_KEY', None)
    if ncbi_api_key and ncbi_api_key != "your_ncbi_api_key":
        cmd.extend(["--api-key", ncbi_api_key])
    
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        
        if result.returncode != 0:
            print(f"Warning: NCBI product API failed: {result.stderr}")
            return {}
        
        # Parse JSON lines and extract transcript accessions
        protein_to_transcript = {}
        
        for line in result.stdout.strip().split('\n'):
            if not line.strip():
                continue
            
            try:
                data = json.loads(line)
                
                # Extract transcript info
                if 'transcripts' in data:
                    for transcript in data['transcripts']:
                        transcript_acc = transcript.get('accession_version')
                        
                        # Get protein accession if available
                        if 'protein' in transcript:
                            protein_acc = transcript['protein'].get('accession_version')
                            if protein_acc and transcript_acc:
                                protein_to_transcript[protein_acc] = transcript_acc
            
            except json.JSONDecodeError:
                continue
        
        print(f"Fetched {len(protein_to_transcript)} transcript accessions")
        return protein_to_transcript
    
    except Exception as e:
        print(f"Error fetching transcript accessions: {e}")
        return {}


def _match_gene_to_uniprot(gene, uniprot_data, protein_sequences):
    """
    Helper function for parallel UniProt matching.
    Returns tuple: (protein_id, matched_data or None)
    """
    protein_id = gene.get('protein_id')
    if not protein_id:
        return (None, None)
    
    # Strip version number for matching
    protein_id_base = protein_id.split('.')[0] if '.' in protein_id else protein_id
    
    # First attempt: Match by RefSeq cross-reference
    for uniprot_acc, data in uniprot_data.items():
        refseq_ids = data.get('refseq_ids', [])
        for refseq_id in refseq_ids:
            refseq_base = refseq_id.split('.')[0] if '.' in refseq_id else refseq_id
            if protein_id_base == refseq_base:
                return (protein_id, data)
    
    # Second attempt: Match by sequence
    if protein_id in protein_sequences:
        ncbi_seq = protein_sequences[protein_id]
        for uniprot_acc, data in uniprot_data.items():
            uniprot_seq = data.get('sequence', '')
            if ncbi_seq and uniprot_seq and ncbi_seq == uniprot_seq:
                return (protein_id, data)
    
    return (protein_id, None)


def enrich_with_uniprot(genes, organism_id, protein_sequences):
    """
    Fetch UniProt data for the organism and match with genes using parallel processing.
    
    Args:
        genes: List of gene dicts from GFF
        organism_id: NCBI Taxonomy ID
        protein_sequences: Dict of protein_id -> sequence from NCBI
        
    Returns:
        Dict mapping protein_id to UniProt parsed data
    """
    if not organism_id:
        print("Warning: No organism_id provided, skipping UniProt enrichment")
        return {}
    
    print(f"Fetching UniProt data for organism {organism_id}...")
    
    # Fetch all reviewed proteins for this organism
    uniprot_entries = fetch_uniprot_by_organism(organism_id, limit=10000)
    
    if not uniprot_entries:
        print("Warning: No UniProt entries found for this organism")
        return {}
    
    print(f"Retrieved {len(uniprot_entries)} UniProt entries")
    
    # Parse all entries
    uniprot_data = {}
    for entry in uniprot_entries:
        parsed = parse_uniprot_entry(entry)
        uniprot_data[parsed['uniprot_accession']] = parsed
    
    # Match UniProt data to genes in parallel
    print(f"Matching {len(genes)} genes to UniProt data using parallel processing...")
    num_processes = min(mp.cpu_count(), len(genes))
    
    matched = {}
    if num_processes > 1 and len(genes) > 100:  # Only parallelize for large gene sets
        with mp.Pool(processes=num_processes) as pool:
            match_func = partial(_match_gene_to_uniprot, uniprot_data=uniprot_data, 
                               protein_sequences=protein_sequences)
            results = pool.map(match_func, genes)
        
        # Collect results
        for protein_id, data in results:
            if protein_id and data:
                matched[protein_id] = data
    else:
        # Sequential for small gene sets
        for gene in genes:
            protein_id, data = _match_gene_to_uniprot(gene, uniprot_data, protein_sequences)
            if protein_id and data:
                matched[protein_id] = data
    
    match_count = len(matched)
    print(f"Matched {match_count} genes with UniProt data ({match_count/len(genes)*100:.1f}%)")
    
    return matched


def getGeneData(accession, cgviewJSON, work_dir="datasets", organism_id=None,
                valid_chromosomes=None, progress_cb=None):
    """
    Collect gene data using NCBI Datasets API + UniProt enrichment.
    
    Hybrid approach:
    1. Fetch gene IDs from NCBI GFF file
    2. Fetch gene and product summaries from NCBI Datasets API
    3. Load transcript and protein sequences from FASTA files
    4. Fetch UniProt annotations by organism taxonomy ID
    5. Match and merge: NCBI data (primary) + UniProt enrichment (fills gaps)
    6. Calculate protein properties
    7. Build comprehensive gene records with both NCBI and UniProt descriptions
    
    Args:
        accession: Genome accession number
        cgviewJSON: CGView JSON object for visualization
        work_dir: Working directory with NCBI dataset
        organism_id: NCBI Taxonomy ID (from genome summary)
        valid_chromosomes: Optional iterable of chromosome accessions that were
            actually persisted as contigs (from getChromosomeData). When given,
            genes whose chromosome accession is NOT in this set are dropped from
            BOTH the returned gene_data and the CGView features. This filters out
            genes annotated on unplaced scaffolds / alt loci / patch sequences
            (common in large assemblies like human) that NCBI reports but which
            never make it into the viewer as contigs — leaving them in produced a
            CGView JSON with features pointing at contigs that don't exist.
        progress_cb: Optional callable(fraction: float, step: str) used to stream
            sub-progress for this (often multi-minute) step. `fraction` is 0..1
            within the step; the caller maps it onto the overall job percentage.
        
    Returns:
        Tuple of (geneData list, updated cgviewJSON)
    """
    print("="*80)
    print("GENE DATA COLLECTION (NCBI Datasets + UniProt Enrichment)")
    print("="*80)

    # Normalise the valid-chromosome filter to a set for O(1) membership checks.
    # `None` means "no filtering" (back-compat); an empty set would drop every
    # gene, so treat that as "no filtering" too rather than silently emptying
    # the annotation.
    valid_chr_set = set(valid_chromosomes) if valid_chromosomes else None
    dropped_off_chromosome = 0
    
    # Step 1: Extract gene IDs from GFF
    print("\nStep 1: Extracting gene IDs from GFF...")
    gene_ids, work_dir_returned = extractGeneIDs(accession, work_dir)
    print(f"Found {len(gene_ids)} gene IDs")
    
    if not gene_ids:
        print("Warning: No genes found")
        return [], cgviewJSON
    
    # Step 2: Load sequences from FASTA files
    print("\nStep 2: Loading sequences from FASTA files...")
    rna_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "rna.fna")
    protein_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "protein.faa")
    
    transcript_fasta = SeqIO.index(rna_path, "fasta")
    protein_fasta = SeqIO.index(protein_path, "fasta")
    print(f"Loaded {len(transcript_fasta)} RNA sequences and {len(protein_fasta)} protein sequences")
    
    # Step 3: Fetch gene and product summaries from NCBI
    print("\nStep 3: Fetching gene and product summaries from NCBI...")
    if progress_cb:
        progress_cb(0.05, "Fetching NCBI gene/product summaries")
    gene_summaries = fetchGeneSummaries(gene_ids, work_dir)
    product_summaries = fetchProductSummaries(gene_ids, work_dir)
    print(f"Fetched {len(gene_summaries)} gene summaries and {len(product_summaries)} product summaries")
    
    # Create lookup dictionaries
    gene_dict = {}
    for gene_summary in gene_summaries:
        if 'gene' in gene_summary and 'gene_id' in gene_summary['gene']:
            gene_id = str(gene_summary['gene']['gene_id'])
            gene_dict[gene_id] = gene_summary
    
    product_dict = {}
    for product_summary in product_summaries:
        if 'product' in product_summary and 'gene_id' in product_summary['product']:
            gene_id = str(product_summary['product']['gene_id'])
            product_dict[gene_id] = product_summary
    
    # Find valid genes (have both summaries)
    valid_gene_ids = set(gene_dict.keys()) & set(product_dict.keys())
    skipped_count = len(gene_ids) - len(valid_gene_ids)
    
    if skipped_count > 0:
        print(f"Warning: Skipping {skipped_count} genes missing from API responses")
    
    print(f"Processing {len(valid_gene_ids)} genes with complete data")
    
    # Step 4: Fetch UniProt data for enrichment
    print("\nStep 4: Fetching UniProt enrichment data...")
    uniprot_data_list = []
    uniprot_by_refseq = {}
    
    if organism_id:
        # Fetch *all* reviewed UniProt entries for the organism. The previous
        # hardcoded limit=10000 silently truncated large model proteomes (e.g.
        # human has ~20k reviewed Swiss-Prot entries), so genes matching an
        # entry past the cutoff got no enrichment. The cap below is effectively
        # "no limit" while still bounding pathological cases; override with
        # UNIPROT_MAX_ENTRIES if ever needed.
        #
        # NOTE: this query is reviewed-only (Swiss-Prot). For non-model
        # vertebrates with few curated entries, set UNIPROT_INCLUDE_UNREVIEWED
        # is NOT yet wired here — see fetch_uniprot_by_organism if you want to
        # broaden to TrEMBL for fuller (but noisier) annotation.
        uniprot_limit = int(os.getenv("UNIPROT_MAX_ENTRIES", "200000"))
        if progress_cb:
            progress_cb(0.2, "Fetching UniProt entries for organism")
        uniprot_data_list = fetch_uniprot_by_organism(organism_id, limit=uniprot_limit)
        print(f"Fetched {len(uniprot_data_list)} UniProt entries")
        
        # Index by RefSeq protein accessions for matching
        for uniprot_entry in uniprot_data_list:
            parsed = parse_uniprot_entry(uniprot_entry)
            refseq_ids = parsed.get('refseq_ids', [])  # Fixed: use 'refseq_ids' not 'refseq_protein_ids'
            for refseq_id in refseq_ids:
                uniprot_by_refseq[refseq_id] = parsed
        
        print(f"Mapped {len(uniprot_by_refseq)} RefSeq IDs to UniProt data")
    else:
        print("Warning: No organism_id provided, skipping UniProt enrichment")
    
    # Step 5: Process each gene
    print("\nStep 5: Processing genes and merging data...")
    gene_data = []
    gene_types = []
    uniprot_enriched_count = 0

    total_to_process = len(valid_gene_ids)
    # ~20 progress pings across the gene loop, regardless of genome size, mapped
    # into the back 70% of this step's band so it never reports lower than the
    # NCBI/UniProt fetch sub-steps above.
    report_every = max(1, total_to_process // 20)

    for i, gene_id in enumerate(valid_gene_ids, 1):
        if i % 100 == 0:
            print(f"  Processed {i}/{total_to_process} genes...")
        if progress_cb and (i % report_every == 0):
            progress_cb(0.3 + 0.7 * (i / total_to_process),
                        f"Merging gene + UniProt data ({i}/{total_to_process} genes)")
        
        gene_summary = gene_dict[gene_id]
        product_summary = product_dict[gene_id]
        
        # Extract NCBI data
        gene = gene_summary['gene']
        product = product_summary['product']
        
        # Basic gene information from NCBI
        gene_name_ncbi = gene.get('description') or gene.get('symbol') or f"Gene {gene_id}"
        gene_function_ncbi = gene.get('summary', [{}])[0].get('description', 'No description available') if 'summary' in gene else 'No description available'
        symbol = gene.get('symbol')
        gene_type = gene.get('type') or product.get('type', 'N/A')
        
        # Track gene types for legend
        if gene_type not in gene_types:
            gene_types.append(gene_type)
        
        # Get accessions and sequences from product data
        transcript_accession = None
        protein_accession = None
        transcript_seq = None
        protein_seq = None
        chr_accession = None
        start = None
        stop = None
        orientation = 'plus'
        locus_tag = gene.get('locus_tag')
        
        if 'transcripts' in product and len(product['transcripts']) > 0:
            transcript = product['transcripts'][0]
            transcript_accession = transcript.get('accession_version')
            
            # Get sequences
            if transcript_accession and transcript_accession in transcript_fasta:
                transcript_seq = str(transcript_fasta[transcript_accession].seq)
            
            # Get protein data for protein-coding genes
            if gene_type == "PROTEIN_CODING" and "protein" in transcript:
                protein_accession = transcript['protein'].get('accession_version')
                if protein_accession and protein_accession in protein_fasta:
                    protein_seq = str(protein_fasta[protein_accession].seq)
            
            # Get genomic location
            if 'genomic_locations' in transcript and len(transcript['genomic_locations']) > 0:
                location = transcript['genomic_locations'][0]
                chr_accession = location.get('genomic_accession_version')
                
                if 'genomic_range' in location:
                    genomic_range = location['genomic_range']
                    start = int(genomic_range.get('begin', 0))
                    stop = int(genomic_range.get('end', 0))
                    orientation_str = genomic_range.get('orientation', 'plus')
                    orientation = 'plus' if orientation_str == 'plus' else 'minus'
        
        # Calculate nucleotide properties
        gc_content = None
        gc_skew = None
        if transcript_seq:
            gc_content = getGCContent(transcript_seq)
            gc_skew = getGCskew(transcript_seq)
        
        # Calculate protein properties. Per-residue composition ratios
        # (cys/met/trp/tyr) are NOT computed here — the Rails ingester runs a
        # single SQL UPDATE over genes.protein_sequence after insert, so the
        # protein string never has to be scanned in Python just to count letters.
        molecular_weight = None
        isoelectric_point = None
        uv_absorbance = None

        if protein_seq:
            molecular_weight = calculateWeight(protein_seq)
            isoelectric_point = calculateIsoelectricPoint(protein_seq)
            uv_absorbance = getUVAbsorbance(protein_seq, molecular_weight)
        
        # Get UniProt enrichment if available
        uniprot_data = uniprot_by_refseq.get(protein_accession, {}) if protein_accession else {}
        if uniprot_data:
            uniprot_enriched_count += 1
        
        # Merge descriptions: Keep both NCBI and UniProt
        # Use UniProt protein name if available, otherwise NCBI
        gene_name = uniprot_data.get('protein_name') or gene_name_ncbi
        
        # Combine gene functions from both sources
        gene_function_uniprot = uniprot_data.get('function', '')
        if gene_function_uniprot and gene_function_ncbi and gene_function_ncbi != 'No description available':
            # Both sources have descriptions - combine them
            gene_function = f"{gene_function_ncbi} | UniProt: {gene_function_uniprot}"
        elif gene_function_uniprot:
            # Only UniProt has description
            gene_function = gene_function_uniprot
        else:
            # Only NCBI or neither
            gene_function = gene_function_ncbi
        
        # Build gene info dict
        # Skip genes without chromosome location (required field)
        if not chr_accession:
            continue

        # Skip genes that aren't on one of the assembled chromosomes that were
        # persisted as CGView contigs. Without this, genes on unplaced
        # scaffolds / alt loci / patches leak into the CGView features (and the
        # genes table) referencing a contig that isn't in the viewer.
        if valid_chr_set is not None and chr_accession not in valid_chr_set:
            dropped_off_chromosome += 1
            continue
        
        gene_info = {
            # Basic identifiers (NCBI primary)
            "name": gene_name,
            "gene_function": gene_function,
            "transcript_accession": transcript_accession,
            "protein_accession": protein_accession,
            "chr_accession": chr_accession,
            "genome_accession": accession,
            "gene_id": gene_id,
            "symbol": symbol,
            "gene_type": gene_type,
            "locus_tag": locus_tag,
            "start": start,
            "stop": stop,
            "orientation": orientation,
            
            # Sequences
            "nucleotide_sequence": transcript_seq,
            "protein_sequence": protein_seq,
            
            # Calculated properties
            "molecular_weight": molecular_weight,
            "gc_content": gc_content,
            "gc_skew": gc_skew,
            "theoretical_pi": isoelectric_point,
            # cysteine_content / methionine_content / cys_met_ratio /
            # tryptophan_content / tyrosine_content / tryp_tyr_ratio are filled
            # in by Postgres after this row lands in the genes table (see
            # PipelineArtifactIngester#recompute_protein_ratios!).
            "uv_absorbance": uv_absorbance,
            
            # GO terms from UniProt (properly structured JSON arrays)
            "go_molecular_functions": uniprot_data.get('go_molecular_function', []),
            "go_biological_processes": uniprot_data.get('go_biological_process', []),
            "go_cellular_components": uniprot_data.get('go_cellular_component', []),
            
            # UniProt-specific enrichment (all as JSON arrays/objects, not strings)
            "uniprot_accession": uniprot_data.get('uniprot_accession'),
            "protein_name_full": uniprot_data.get('protein_name_full'),
            "gene_synonyms": uniprot_data.get('gene_synonyms', []),  # List of strings
            "keywords": uniprot_data.get('keywords', []),  # List of strings
            "pathway": uniprot_data.get('pathway', []),  # List of pathway descriptions
            "catalytic_activity": uniprot_data.get('catalytic_activity', []),  # List of {reaction, ec, rhea_id, chebi_ids}
            "subunit_structure": uniprot_data.get('subunit_structure'),  # String describing quaternary structure
            "tissue_specificity": uniprot_data.get('tissue_specificity'),  # String
            "disease_association": uniprot_data.get('disease_association', []),  # List of disease IDs
            "subcellular_location": uniprot_data.get('subcellular_location', []),  # List of strings
            "protein_families": uniprot_data.get('protein_families', []),  # List of strings
            # Positions below are on UniProt's canonical isoform, which is not
            # necessarily `protein_sequence`.
            "domains": uniprot_data.get('domains', []),  # List of {name, type, start, end}
            "active_sites": uniprot_data.get('active_sites', []),  # List of {description, position}
            "binding_sites": uniprot_data.get('binding_sites', []),  # List of {description (ligand), ligand_id, start, end}
            "transmembrane_regions": uniprot_data.get('transmembrane_regions', []),  # List of {start, end}
            "signal_peptide": uniprot_data.get('signal_peptide'),  # {start, end} or None
            "pdb_ids": uniprot_data.get('pdb_ids', []),  # List of PDB IDs
            "interpro_ids": uniprot_data.get('interpro_ids', []),  # List of InterPro IDs
            "pfam_ids": uniprot_data.get('pfam_ids', []),  # List of Pfam IDs
            "ec_numbers": uniprot_data.get('ec_numbers', []),  # List of EC numbers
            "protein_existence": uniprot_data.get('protein_existence'),  # Evidence level string
            
            "gene_placed": True
        }
        
        # Add CGView feature
        feature_type = 'CDS' if gene_type == 'PROTEIN_CODING' else gene_type
        legend = 'CDS - REV' if gene_type == 'PROTEIN_CODING' and orientation == 'minus' else 'CDS - FWD' if gene_type == 'PROTEIN_CODING' else gene_type
        source = 'PROTEIN_CODING' if gene_type == 'PROTEIN_CODING' else 'NON_PROTEIN_CODING'
        
        cgviewJSON['cgview']['features'].append({
            "type": feature_type,
            "name": gene_name,
            "start": start,
            "stop": stop,
            "strand": -1 if orientation == "minus" else 1,
            "source": source,
            "contig": chr_accession,
            "legend": legend,
            "meta": {
                "Gene Name": gene_name,
                "Protein Accession": protein_accession if protein_accession else "N/A",
                "UniProt Accession": uniprot_data.get('uniprot_accession', "N/A"),
                "Gene ID": gene_id,
                "Locus Tag": locus_tag,
                "Gene Type": gene_type,
                "Gene Symbol": symbol,
                # Add GO terms for frontend display
                "go_molecular_functions": uniprot_data.get('go_molecular_function', []),
                "go_biological_processes": uniprot_data.get('go_biological_process', []),
                "go_cellular_components": uniprot_data.get('go_cellular_component', [])
            }
        })
        
        gene_data.append(gene_info)
    
    print(f"\n✅ Processed {len(gene_data)} genes")
    if valid_chr_set is not None:
        print(f"   - Dropped {dropped_off_chromosome} genes not on an assembled chromosome "
              f"({len(valid_chr_set)} valid chromosomes)")
    placed = len(gene_data)
    pct = (uniprot_enriched_count / placed * 100) if placed else 0.0
    print(f"   - UniProt enriched: {uniprot_enriched_count} ({pct:.1f}%)")
    print(f"   - With protein sequences: {sum(1 for g in gene_data if g['protein_sequence'])}")
    print(f"   - With GO annotations: {sum(1 for g in gene_data if g['go_molecular_functions'] or g['go_biological_processes'])}")
    
    # Step 6: Set CGView legend
    print("\nStep 6: Configuring CGView legend...")
    cgviewJSON = setLegendItems(gene_types, cgviewJSON)
    
    print("="*80)
    return gene_data, cgviewJSON
