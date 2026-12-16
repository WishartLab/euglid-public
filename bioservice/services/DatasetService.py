from tools.NCBIDatasets import *
from services.CGViewPlots import calculate_plots
from services.ProteinCalculations import *
from services.CGViewTemplate import setLegendItems

# The plots a reference map is built with. CGViewPlots also computes GC skew,
# which is not drawn: it marks a bacterium's replication origin and terminus
# and says nothing on a eukaryotic chromosome.
MAP_PLOT_TYPES = ("gc-content",)
from services.assembly_metadata import (
    attach_sequence_metadata, index_by_accession, normalize_sequence_rows,
)
from Bio import SeqIO
import json
import multiprocessing as mp
from typing import Dict, List, Tuple
from tqdm import tqdm
import os
import glob

# Chromosome workers are spawned, never forked. This runs inside the uvicorn
# process, where concurrent builds each run on their own thread, and a forked
# child keeps every lock exactly as it stood at the fork: one that another
# build's thread held at that instant stays held in the child forever. On
# 2026-10-07 that hung ten reference builds on the pipeline host at
# "Processing chromosome data" (workers asleep on a futex, no CPU used) until
# the caller's six-hour timeout. A spawned worker re-imports this module
# (about 0.4 s) and inherits no locks.
_CHROMOSOME_POOL_CONTEXT = mp.get_context("spawn")

def findChromosomeFile(chromosome_name, accession, work_dir):
  """
  Find the chromosome FASTA file with flexible name matching.
  Handles variations like: chr1, Chr01, chr01, chrI, chr_LG1, etc.

  Args:
    chromosome_name: Expected chromosome name (e.g., "chr1", "chrM")
    accession: Genome accession number
    work_dir: Working directory

  Returns:
    Path to the chromosome file, or None if not found
  """
  data_dir = os.path.join(work_dir, "ncbi_dataset", "data", accession)
  return locateChromosomeFasta(data_dir, chromosome_name)

def processChromosomeDatasets(args: Tuple[str, str, str, int, int]) -> Tuple[Dict, Dict]:
  """
  Process a single chromosome: read sequence from file and calculate plots.
  
  Args:
    args: Tuple of (chromosome name, genome accession, chromosome FASTA path,
      cumulative_length, genomeLength). The path is the one getChromosomeData
      located and checked; a name can belong to more than one molecule, so the
      worker never looks a file up by name again.
  Returns:
    Tuple of (chromosome data dict, plot data dict).
  """
  import os
  chromosomeName, accession, chr_fna_path, cumulativeLength, genomeLength = args
  print(f"Processing chromosome: {chromosomeName} from {chr_fna_path}")
  genomeFile = SeqIO.read(chr_fna_path, "fasta")

  try:
    chromosomeSeq = str(genomeFile.seq)
    chr_accession = genomeFile.id
    # Biopython holds its own copy of the bases. Nothing below needs the record
    # again, and on a 290 Mbp chromosome that copy is 290 MB per worker.
    genomeFile = None
    # Use genome-wide window size for all chromosomes (including MT) for consistent plot visualization
    window_size, step_size = getWindowStep(genomeLength)

    # Calculate plots
    plots = calculate_plots(chromosomeSeq, window_size, step_size, deviation="average")

    # Create chromosome data.
    #
    # The sequence itself is deliberately NOT returned. It used to travel back
    # to the parent process (pickled through the multiprocessing pool), into
    # chromosomes.jsonl, and on into `chromosomes.sequence` — a column the
    # 2026-07-21 migration dropped in favour of the on-disk reference FASTA. The
    # bases are still right here in `chromosomeSeq`, so the per-contig tallies
    # Postgres used to recompute with LENGTH(REPLACE(sequence, ...)) are counted
    # once, now, and only the numbers travel. `fna_path` lets the pipeline build
    # the reference FASTA from the same file before the work directory goes away.
    #
    # Counted case-insensitively without folding the string first: soft-masked
    # assemblies are lowercase in places, and `chromosomeSeq.upper()` would be
    # another full-size copy for the sake of four tallies. Two passes each are
    # memchr-speed and allocate nothing.
    def base_count(base):
      return chromosomeSeq.count(base) + chromosomeSeq.count(base.lower())

    chromosome_dict = {
      "chr_accession": chr_accession,
      "submission_id": accession,
      "fna_path": chr_fna_path,
      "sequence_length": len(chromosomeSeq),
      "adenine_count": base_count("A"),
      "cytosine_count": base_count("C"),
      "thymine_count": base_count("T"),
      "guanine_count": base_count("G"),
    }
    
    # Offset positions by cumulative length to create genome-wide coordinates
    for plotType in MAP_PLOT_TYPES:
      plots[plotType]["positions"] = [int(pos + cumulativeLength) for pos in plots[plotType]["positions"]]

    return chromosome_dict, plots
    
  except Exception as e:
    return None, {"error": f"Error processing chromosome {chromosomeName}: {str(e)}"}

def getGenomeSummary(accession, cgviewJSON, work_dir="datasets"):
  """Get genome summary from NCBI dataset.
  
  NOTE: This is the old NCBI-only version. For production use,
  services.GeneDataUniProt.getGenomeSummary() should be used instead,
  which also extracts the organism taxonomy ID for UniProt enrichment.
  
  Args:
      accession: Genome accession number
      cgviewJSON: CGView JSON object
      work_dir: Working directory containing the dataset
  """
  import os
  summary_path = os.path.join(work_dir, "ncbi_dataset", "data", "assembly_data_report.jsonl")
  with open(summary_path, 'r') as summaryFile:
    summary = json.load(summaryFile)

  # Safely extract fields with defaults
  assemblyInfo = summary.get("assemblyInfo", {})
  assemblyName = assemblyInfo.get("assemblyName", "Unknown")

  pairedAccession = summary.get("pairedAccession")
  organism = summary.get("organism", {})
  genomeName = organism.get("organismName", "Unknown")
  
  assemblyStats = summary.get("assemblyStats", {})
  seqLength = int(assemblyStats.get("totalSequenceLength", 0))
  chromosomes = assemblyStats.get("totalNumberOfChromosomes", 0)
  
  annotationInfo = summary.get("annotationInfo", {})
  stats = annotationInfo.get("stats", {})
  geneCounts = stats.get("geneCounts", {})
  
  genes = geneCounts.get("total", 0)
  proteinCoding = geneCounts.get("proteinCoding", 0)
  nonCoding = geneCounts.get("nonCoding", 0)
  pseudogenes = geneCounts.get("pseudogene", 0)
  otherGenes = geneCounts.get("otherGenes", 0)

  genomeSummary = {
    "genome_summary": {
      "paired_accession": pairedAccession,
      "assembly_name": assemblyName,
      "genome_name": genomeName,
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

  return genomeSummary, cgviewJSON

def getChromosomeData(accession, cgviewJSON, work_dir="datasets"):
  """Get chromosome data from NCBI dataset.
  
  Args:
      accession: Genome accession number
      cgviewJSON: CGView JSON object
      work_dir: Working directory containing the dataset
  """
  import os
  chromosomeDataList = []
  
  # Initialize plot data structure. GC content only: a eukaryote map carries
  # no GC skew (services/cgview_gene_features.py, RETIRED_PLOT_SOURCES).
  plotData = {
    plotType: {"positions": [], "scores": [], "axisMin": 1.0, "axisMax": 0.0} for plotType in MAP_PLOT_TYPES
  }
  
  # First pass: calculate total genome length and collect chromosome info.
  # Every assembled molecule must have a FASTA. Missing files fail the build;
  # the second pass uses the same validated list to retain aligned offsets.
  genomeLength = 0
  chromosomeInfo = []
  locatedChromosomes = []   # list of dicts: {name, path, accession, length, cumulative}
  currentLength = 0
  # Parse the sequence report ONCE (memoized), deriving the chr-name and RefSeq
  # accession lists from the same pass so they stay index-aligned. Previously
  # this made two separate fetchAssembledChromosomes() calls.
  sequenceReport = fetch_sequence_report(accession)
  assembledMolecules = [
    r for r in sequenceReport
    if r.get("role") == "assembled-molecule"
  ]
  chromosomeNames = [r["chr_name"] for r in assembledMolecules]              # names (1, 2, 3, W, Z, etc.)
  chromosomeAccessions = [r.get("refseq_accession") or r.get("genbank_accession") for r in assembledMolecules]
  # The same rows, normalised to the `chromosomes` columns (name, ucsc_name,
  # role, assembly_unit, molecule_type, genbank_accession) and indexed by
  # either accession, so each per-contig record below can carry them.
  sequenceMetadata = index_by_accession(normalize_sequence_rows(sequenceReport))
  # Each molecule's file, keyed by accession: a chr_name can repeat (cucumber's
  # mitochondrial chromosomes 1-3 beside its nuclear 1-3), an accession cannot.
  moleculeFiles = {m["accession"]: m for m in assembledMoleculeFiles(sequenceReport)}
  data_dir = os.path.join(work_dir, "ncbi_dataset", "data", accession)

  for chrName, chrAcc in zip(chromosomeNames, chromosomeAccessions):
    chrNameWithPrefix = chrName if chrName.startswith("chr") else f"chr{chrName}"

    molecule = moleculeFiles.get(chrAcc)
    chr_fna_path = (locateMoleculeFasta(data_dir, molecule) if molecule
                    else findChromosomeFile(chrNameWithPrefix, accession, work_dir))

    if not chr_fna_path:
      raise ValueError(f"Reference integrity: missing chromosome FASTA for {chrNameWithPrefix} ({chrAcc})")

    print(f"Found chromosome: {chrNameWithPrefix} at {chr_fna_path}")
    chrFASTA = SeqIO.read(chr_fna_path, "fasta")
    if molecule and chrFASTA.id not in molecule["aliases"]:
      raise ValueError(
        f"Reference integrity: {os.path.basename(chr_fna_path)} holds {chrFASTA.id}, "
        f"not {chrNameWithPrefix} ({chrAcc})")
    chrLength = len(str(chrFASTA.seq))
    chromosomeInfo.append({
      "id": chrAcc,
      "length": chrLength,
      "description": chrFASTA.description
    })
    locatedChromosomes.append({
      "name": chrNameWithPrefix,
      "path": chr_fna_path,
      "accession": chrAcc,
      "length": chrLength,
      "cumulative": currentLength,
    })
    genomeLength += chrLength
    currentLength += chrLength

    # `name` is the accession: it is the identifier every feature, the
    # gene-structures window and the variant overlay resolve contigs by.
    # `label` is what the fork draws on the contig's backbone arc — the NCBI
    # chromosome name (I, II, MT, 2L, X), never used as a key.
    cgviewJSON['cgview']['sequence']['contigs'].append({
      "id": chrAcc,
      "name": chrAcc,
      "label": chrName.strip(),
      "length": chrLength
    })

  if not locatedChromosomes:
    # Surface a helpful error instead of a cryptic IndexError. This usually
    # means downloadGenomeDataset produced a different on-disk layout than
    # expected (e.g. a hydrated single-file FASTA instead of per-chromosome
    # files).
    data_dir = os.path.join(work_dir, "ncbi_dataset", "data", accession)
    available = []
    try:
      available = sorted(os.listdir(data_dir))
    except OSError:
      pass
    raise Exception(
      "No per-chromosome FASTA files were located in "
      f"{data_dir!r}. Expected files like chrI.fna, chrII.fna, etc. "
      f"Found: {available}"
    )

  chromosomeArgs = [
    (c["name"], accession, c["path"], c["cumulative"], genomeLength)
    for c in locatedChromosomes
  ]

  # Never spawn more processes than there are chromosomes to process. This was
  # especially wasteful for small genomes, and became actively harmful when
  # multiple artifact-only builds ran concurrently. CHROMOSOME_WORKERS lets a
  # production host reserve cores for MMseqs2 and other requests.
  configuredProcesses = int(os.getenv("CHROMOSOME_WORKERS") or mp.cpu_count())
  numProcesses = max(1, min(configuredProcesses, len(chromosomeArgs)))
  
  print(f"Processing {len(chromosomeInfo)} chromosomes using {numProcesses} CPU cores")
  
  # Process chromosomes in parallel
  if numProcesses > 1 and len(chromosomeArgs) > 1:
    pool = None
    try:
      pool = _CHROMOSOME_POOL_CONTEXT.Pool(processes=numProcesses)
      results = list(tqdm(pool.imap(processChromosomeDatasets, chromosomeArgs), 
                         total=len(chromosomeArgs), desc="Processing chromosomes"))
      
      for result in results:
        chromosome_dict, plots = result
        if chromosome_dict is None or isinstance(plots, dict) and "error" in plots:
          raise ValueError(f"Reference integrity: chromosome processing failed: {plots}")
          
        # Aggregate plot data
        for plotType in MAP_PLOT_TYPES:
          plotData[plotType]["positions"].extend(plots[plotType]["positions"])
          plotData[plotType]["scores"].extend(plots[plotType]["scores"])
          
          # Update axis min/max
          if plots[plotType]["scores"]:
            plotData[plotType]["axisMin"] = min(plotData[plotType]["axisMin"], min(plots[plotType]["scores"]))
            plotData[plotType]["axisMax"] = max(plotData[plotType]["axisMax"], max(plots[plotType]["scores"]))
        
        chromosomeDataList.append(attach_sequence_metadata(chromosome_dict, sequenceMetadata))
        
    except Exception as e:
      print(f"Error in multiprocessing: {e}")
      raise e
    finally:
      if pool is not None:
        pool.close()
        pool.join()  # Wait for all processes to complete
        print("Multiprocessing pool cleaned up successfully")
  else:
    # Fallback to sequential processing
    print("Using sequential processing (single process)")
    for args in tqdm(chromosomeArgs, desc="Processing chromosomes"):
      chromosome_dict, plots = processChromosomeDatasets(args)
      if chromosome_dict is None or isinstance(plots, dict) and "error" in plots:
        raise ValueError(f"Reference integrity: chromosome processing failed: {plots}")
        
      # Aggregate plot data
      for plotType in MAP_PLOT_TYPES:
        plotData[plotType]["positions"].extend(plots[plotType]["positions"])
        plotData[plotType]["scores"].extend(plots[plotType]["scores"])
        
        # Update axis min/max
        if plots[plotType]["scores"]:
          plotData[plotType]["axisMin"] = min(plotData[plotType]["axisMin"], min(plots[plotType]["scores"]))
          plotData[plotType]["axisMax"] = max(plotData[plotType]["axisMax"], max(plots[plotType]["scores"]))
      
      chromosomeDataList.append(attach_sequence_metadata(chromosome_dict, sequenceMetadata))
  
  # Check if we have any chromosomes processed
  if not chromosomeDataList:
    raise Exception("No chromosomes were successfully processed")
  
  # Sort positions and scores to ensure sequential order
  for plotType in MAP_PLOT_TYPES:
    if plotData[plotType]["positions"]:  # Check if we have data
      pos_scores = list(zip(plotData[plotType]["positions"], plotData[plotType]["scores"]))
      pos_scores.sort(key=lambda x: x[0])
      plotData[plotType]["positions"], plotData[plotType]["scores"] = zip(*pos_scores)
  
  # Calculate genome GC content for baseline
  genomeGCContent = fetchGCContent(accession) / 100
  
  # Add plot objects to CGView JSON
  cgviewJSON["cgview"]["plots"] = [
    {
      "name": "gc-content",
      "source": "gc-content",
      "positions": list(plotData["gc-content"]["positions"]),
      "scores": list(plotData["gc-content"]["scores"]),
      "axisMin": plotData["gc-content"]["axisMin"],
      "axisMax": plotData["gc-content"]["axisMax"],
      "baseline": genomeGCContent,
      "legend": "GC Content"
    }
  ]
  
  print(f"Calculated plots: GC-content (len={len(plotData['gc-content']['positions'])})")
  
  return chromosomeDataList, cgviewJSON

def getGeneIDs(accession, work_dir="datasets"):
  """
  Extract unique gene IDs from the GFF file.
  Args:
    accession (str): The genome accession number
    work_dir (str): Working directory containing NCBI dataset
    
  Returns:
    list: List of unique gene IDs (numbers only) in the order they were found
  """
  import os
  gene_ids = []  # Use list to maintain order
  seen_ids = set()  # Use set to track uniqueness
  
  gff_file_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "genomic.gff")
  
  try:
    with open(gff_file_path, 'r') as gff_file:
      for line in gff_file:
        # Skip comment lines and empty lines
        if line.startswith('#') or line.strip() == '':
          continue
          
        # Split the line into columns (tab-separated)
        columns = line.strip().split('\t')
        
        # Make sure we have enough columns (GFF has 9 columns)
        if len(columns) < 9:
          continue
          
        # Get the attributes column (9th column, index 8)
        attributes = columns[8]
        
        # Look for GeneID in the attributes
        # Attributes are separated by semicolons, and each attribute is key=value
        for attribute in attributes.split(';'):
          if 'GeneID:' in attribute:
            # Extract the gene ID number
            try:
              # Find the GeneID part and extract the number
              gene_id_part = attribute.split('GeneID:')[1]
              # In case there are other references after it, take only the number
              gene_id_str = gene_id_part.split(',')[0].strip()
              
              # Verify it's only numbers and convert to integer
              if gene_id_str.isdigit():
                gene_id = gene_id_str
                if gene_id not in seen_ids:
                  gene_ids.append(gene_id)
                  seen_ids.add(gene_id)
            except (IndexError, ValueError):
              # Skip malformed entries
              continue
              
  except FileNotFoundError:
    print(f"GFF file not found: {gff_file_path}")
    return []
  except Exception as e:
    print(f"Error reading GFF file: {e}")
    return []
  
  # Return list in the order found
  return gene_ids

def getProteinAccessions(accession, work_dir="datasets"):
  """
  Fetch the list of protein accessions for the given genome accession.
  Only includes proteins that belong to assembled chromosomes.

  Args:
    accession (str): The genome accession number
    work_dir (str): Working directory containing NCBI dataset
  Returns:
    list: A list of protein accessions (with version numbers) from assembled chromosomes
  """
  import os
  protein_accessions = []
  seen_accessions = set()  # Use set to track uniqueness
  
  # Get list of assembled chromosome accessions
  assembled_chromosomes = set(fetchAssembledChromosomes(accession))
  
  gff_file_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "genomic.gff")
  
  try:
    with open(gff_file_path, 'r') as gff_file:
      for line in gff_file:
        # Skip comment lines and empty lines
        if line.startswith('#') or line.strip() == '':
          continue
          
        # Split the line into columns (tab-separated)
        columns = line.strip().split('\t')
        
        # Make sure we have enough columns (GFF has 9 columns)
        if len(columns) < 9:
          continue
          
        # Check if this feature is on an assembled chromosome
        chromosome_accession = columns[0]  # First column is the sequence ID
        if chromosome_accession not in assembled_chromosomes:
          continue
          
        # Only process CDS features (which have protein products)
        feature_type = columns[2]  # Third column is the feature type
        if feature_type != 'CDS':
          continue
          
        # Get the attributes column (9th column, index 8)
        attributes = columns[8]
        
        # Look for protein_id in the attributes
        for attribute in attributes.split(';'):
          if 'protein_id=' in attribute:
            try:
              # Extract the protein accession (includes version number)
              protein_accession = attribute.split('protein_id=')[1].strip()
              
              # Remove any quotes if present
              protein_accession = protein_accession.strip('"\'')
              
              # Add to list if not seen before
              if protein_accession not in seen_accessions:
                protein_accessions.append(protein_accession)
                seen_accessions.add(protein_accession)
            except (IndexError, ValueError):
              # Skip malformed entries
              continue
              
  except FileNotFoundError:
    print(f"GFF file not found: {gff_file_path}")
    return []
  except Exception as e:
    print(f"Error reading GFF file: {e}")
    return []
  
  return protein_accessions

def find_value_in_dict(data, key):
  """
  Recursively search for a key in a nested dictionary and return its value.
  
  Args:
    data: Dictionary or other data structure to search
    key: Key to search for
  Returns:
    The value if found, None otherwise
  """
  if isinstance(data, dict):
    if key in data:
      return data[key]
    for value in data.values():
      result = find_value_in_dict(value, key)
      if result is not None:
        return result
  elif isinstance(data, list):
    for item in data:
      result = find_value_in_dict(item, key)
      if result is not None:
        return result
  return None

def getGeneData(accession, cgviewJSON, work_dir="datasets"):
  """
  DEPRECATED: This function uses the old NCBI Gene API approach.
  
  Use services.GeneDataUniProt.getGeneData() instead, which provides:
  - UniProt enrichment for protein annotations
  - Enhanced GO terms, domains, and protein families
  - Better protein structure and function data
  - Cross-references to PDB, InterPro, Pfam databases
  
  This function is kept only for backwards compatibility and will be removed
  in a future version. It is NOT used in the current pipeline.
  
  Args:
      accession: Genome accession number
      cgviewJSON: CGView JSON object
      work_dir: Working directory containing the dataset
  
  Returns:
      Tuple of (geneData list, cgviewJSON)
  """
  raise DeprecationWarning(
      "DatasetService.getGeneData() is deprecated. "
      "Use services.GeneDataUniProt.getGeneData() for UniProt-enriched gene data."
  )
  print('getting Gene IDs')
  geneIDs, work_dir_returned = extractGeneIDs(accession, work_dir)
  geneData = []
  geneTypes = []
  
  rna_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "rna.fna")
  protein_path = os.path.join(work_dir, "ncbi_dataset", "data", accession, "protein.faa")
  
  transcriptFASTA = SeqIO.index(rna_path, "fasta")
  proteinFASTA = SeqIO.index(protein_path, "fasta")

  geneSummaries = fetchGeneSummaries(geneIDs, work_dir)
  productSummaries = fetchProductSummaries(geneIDs, work_dir)
  print(f'collected all gene data')
  
  # Filter to only process genes that have both summaries
  # Create dictionaries for quick lookup
  gene_dict = {}
  for gene_summary in geneSummaries:
    if 'gene' in gene_summary and 'gene_id' in gene_summary['gene']:
      gene_id = str(gene_summary['gene']['gene_id'])
      gene_dict[gene_id] = gene_summary
  
  product_dict = {}
  for product_summary in productSummaries:
    if 'product' in product_summary and 'gene_id' in product_summary['product']:
      gene_id = str(product_summary['product']['gene_id'])
      product_dict[gene_id] = product_summary
  
  # Find gene IDs that have both gene and product summaries
  valid_gene_ids = set(gene_dict.keys()) & set(product_dict.keys())
  skipped_count = len(geneIDs) - len(valid_gene_ids)
  
  if skipped_count > 0:
    print(f'Warning: Skipping {skipped_count} genes that are missing from API responses')
  
  print(f'running gene annotations for {len(valid_gene_ids)} genes')
  
  # Process only valid genes
  for gene_id in valid_gene_ids:
    gene = gene_dict[gene_id]
    product = product_dict[gene_id]

    # get the name of the feature if no name replace with symbol
    if 'description' in gene['gene']:
      geneName = gene['gene']['description']
    elif 'symbol' in gene['gene']:
      geneName = gene['gene']['symbol']
    else:
      # Fallback to gene_id if neither description nor symbol is available
      geneName = f"Gene {gene['gene'].get('gene_id', 'Unknown')}"

    if 'summary' in gene['gene']:
      geneFunction = gene['gene']['summary'][0]['description']
    else:
      geneFunction = "No description available"
    print(f"Gene Name: {geneName}, Gene ID: {gene['gene']['gene_id']}")
    # getting the accession numbers and sequence if available
    if 'type' in gene['gene']:
      geneType = gene['gene']['type']
    elif 'type' in product['product']:
      geneType = product['product']['type']
    else:
      geneType = "N/A"

    if geneType not in geneTypes:
      geneTypes.append(geneType)

    proteinAccession = None
    proteinSeq = None
    transcriptAccession = None
    transcriptSeq = None
    
    if 'transcripts' in product['product']:
      if 'accession_version' in product['product']['transcripts'][0]:
        transcriptAccession = product['product']['transcripts'][0]['accession_version']
        if transcriptAccession in transcriptFASTA:
          transcriptSeq = str(transcriptFASTA[transcriptAccession].seq)
          gcContent = getGCContent(transcriptSeq)
          gcSkew = getGCskew(transcriptSeq)
      if geneType == "PROTEIN_CODING" and "protein" in product['product']['transcripts'][0]:
        # If the gene is protein-coding, we can also get the protein accession
        proteinAccession = product['product']['transcripts'][0]['protein']['accession_version']

        if proteinAccession in proteinFASTA:
          proteinSeq = str(proteinFASTA[proteinAccession].seq)
          molecularWeight = calculateWeight(proteinSeq)
          isoelectricPoint = calculateIsoelectricPoint(proteinSeq)
          cysteine, methionine, cysMetRatio = getCysMet(proteinSeq)
          tryptophan, tyrosine, trypTyrRatio = getTryptophanTyrosine(proteinSeq)
          uvAbsorbance = getUVAbsorbance(proteinSeq, molecularWeight)

    
    chromosomeAccession = gene['gene']['annotations'][0]['genomic_locations'][0]['genomic_accession_version'] if gene['gene']['annotations'][0]['genomic_locations'] else None
    geneID = gene['gene']['gene_id']
    symbol = gene['gene']['symbol'] if 'symbol' in gene['gene'] else None
    locusTag = gene['gene']['locus_tag'] if 'locus_tag' in gene['gene'] else None
    start = gene['gene']['annotations'][0]['genomic_locations'][0]['genomic_range']['begin']
    stop = gene['gene']['annotations'][0]['genomic_locations'][0]['genomic_range']['end']
    orientation = gene['gene']['annotations'][0]['genomic_locations'][0]['genomic_range']['orientation']

    biologicalProcesses = []
    cellularComponents = []
    molecularFunction = []
    if 'gene_ontology' in gene['gene'] and gene['gene']['gene_ontology'] != {}:
      if 'biological_processes' in gene['gene']['gene_ontology']:
        for bp in gene['gene']['gene_ontology']['biological_processes']:
          biologicalProcesses.append(bp)
      if 'cellular_components' in gene['gene']['gene_ontology']:
        for cc in gene['gene']['gene_ontology']['cellular_components']:
          cellularComponents.append(cc)
      if 'molecular_functions' in gene['gene']['gene_ontology']:
        for mf in gene['gene']['gene_ontology']['molecular_functions']:
          molecularFunction.append(mf)

    geneInfo = {
      "name": geneName,
      "gene_function": geneFunction,
      "transcript_accession": transcriptAccession,
      "protein_accession": proteinAccession,
      "chr_accession": chromosomeAccession,
      "genome_accession": accession,
      "gene_id": int(geneID),
      "symbol": symbol,
      "gene_type": geneType,
      "locus_tag": locusTag,
      "start": int(start),
      "stop": int(stop),
      "orientation": orientation,
      "nucleotide_sequence": transcriptSeq if transcriptSeq else None,
      "protein_sequence": proteinSeq if proteinSeq else None,
      "molecular_weight": molecularWeight if proteinSeq else None,
      "gc_content": gcContent if transcriptSeq else None,
      "gc_skew": gcSkew if transcriptSeq else None,
      "theoretical_pi": isoelectricPoint if proteinSeq else None,
      "cysteine": cysteine if proteinSeq else None,
      "methionine": methionine if proteinSeq else None,
      "cys_met_ratio": cysMetRatio if proteinSeq else None,
      "tryptophan": tryptophan if proteinSeq else None,
      "tyrosine": tyrosine if proteinSeq else None,
      "tryp_tyr_ratio": trypTyrRatio if proteinSeq else None,
      "uv_absorbance": uvAbsorbance if proteinSeq else None,
      "go_molecular_functions": molecularFunction,
      "go_biological_processes": biologicalProcesses,
      "go_cellular_components": cellularComponents,
      "gene_placed": True  # All genes here are on target chromosomes
    }
    
    featureType = 'CDS' if geneType == 'PROTEIN_CODING' else geneType
    legend = 'CDS - REV' if geneType == 'PROTEIN_CODING' and orientation == 'minus' else 'CDS - FWD' if geneType == 'PROTEIN_CODING' else geneType
    source = 'PROTEIN_CODING' if geneType == 'PROTEIN_CODING' else 'NON_PROTEIN_CODING'

    cgviewJSON['cgview']['features'].append({
      "type": featureType,
      "name": geneName,
      "start": start,
      "stop": stop,
      "strand": -1 if orientation == "minus" else 1,
      "source": source,
      "contig": chromosomeAccession,
      "legend": legend,
      "meta": {
        "Gene Name": geneName,
        "Protein Accession": proteinAccession if proteinAccession else "N/A",
        "Gene ID": geneID,
        "Locus Tag": locusTag,
        "Gene Type": geneType,
        "Gene Symbol": symbol
      }
    })

    geneData.append(geneInfo)
  
  print('gene metadata gathered')
  cgviewJSON = setLegendItems(geneTypes, cgviewJSON)
  print('legend set')

  return geneData, cgviewJSON

def getWindowStep(length):
  """
  Calculate appropriate window size and step size based on sequence length.
  Optimized to produce 1,000-5,000 data points for smooth visualization.
  
  Strategy: 
  - window_size = genome_length / 2000 (captures local patterns)
  - step_size = genome_length / 3000 (produces ~3000 data points)
  - Ensures smooth curves without excessive data points
  """
  # Target: ~3000 data points for optimal visualization
  target_points = 3000
  
  # Window should be large enough to smooth noise but small enough to show patterns
  # Use ~1/2000 of genome length (so window covers 0.05% of genome)
  window_size = max(100, int(length / 2000))
  
  # Step determines number of data points
  # step = length / target_points
  step = max(10, int(length / target_points))
  
  # Ensure step is smaller than window for smooth overlap
  if step > window_size:
    step = window_size // 2
  
  return window_size, step

def validateGenomeAssembly(accession):
  """
  Validate genome assembly before downloading:
  1. Check if assembly level is 'Complete' or 'Chromosome'
  2. Check if the accession is the current one
  3. Return current accession if different
  
  Args:
    accession (str): Genome accession number
  
  Returns:
    dict: {
      'valid': bool,
      'reason': str (if invalid),
      'current_accession': str (if different from input),
      'assembly_level': str,
      'organism_name': str
    }
  """
  import subprocess
  import os as _os

  try:
    cmd = ["datasets", "summary", "genome", "accession", accession]
    ncbi_api_key = _os.getenv("NCBI_API_KEY", "")
    if ncbi_api_key and ncbi_api_key != "your_ncbi_api_key":
      cmd.extend(["--api-key", ncbi_api_key])
    
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    
    if result.returncode != 0:
      return {
        'valid': False,
        'reason': f"NCBI API error: {result.stderr}",
        'current_accession': None,
        'assembly_level': None,
        'organism_name': None
      }
    
    data = json.loads(result.stdout)
    
    if "reports" not in data or len(data["reports"]) == 0:
      return {
        'valid': False,
        'reason': "No assembly data found",
        'current_accession': None,
        'assembly_level': None,
        'organism_name': None
      }
    
    report = data["reports"][0]
    assembly_info = report.get("assembly_info", {})
    assembly_level = assembly_info.get("assembly_level", "").lower()
    current_accession = report.get("current_accession")
    organism_name = report.get("organism", {}).get("organism_name", "Unknown")
    
    # Check assembly level
    if assembly_level not in ["complete genome", "chromosome"]:
      return {
        'valid': False,
        'reason': f"Assembly level '{assembly_level}' is not 'Complete Genome' or 'Chromosome'",
        'current_accession': current_accession,
        'assembly_level': assembly_level,
        'organism_name': organism_name
      }
    
    # Check if accession is current
    accession_changed = current_accession and current_accession != accession
    
    return {
      'valid': True,
      'reason': None,
      'current_accession': current_accession if accession_changed else None,
      'assembly_level': assembly_level,
      'organism_name': organism_name
    }
    
  except subprocess.TimeoutExpired:
    return {
      'valid': False,
      'reason': "NCBI API timeout",
      'current_accession': None,
      'assembly_level': None,
      'organism_name': None
    }
  except Exception as e:
    return {
      'valid': False,
      'reason': f"Validation error: {str(e)}",
      'current_accession': None,
      'assembly_level': None,
      'organism_name': None
    }

def cleanupFailedDownload(accession, work_dir="datasets"):
  """
  Clean up files from a failed genome download.
  
  Args:
    accession (str): Genome accession number
    work_dir (str): Working directory containing the dataset
  """
  import shutil
  
  # Remove zip file
  zip_path = os.path.join(work_dir, f"{accession}.zip")
  if os.path.exists(zip_path):
    try:
      os.remove(zip_path)
      print(f"Removed zip file: {zip_path}")
    except Exception as e:
      print(f"Warning: Could not remove zip file {zip_path}: {e}")
  
  # Remove extracted directory
  extracted_dir = os.path.join(work_dir, "ncbi_dataset", "data", accession)
  if os.path.exists(extracted_dir):
    try:
      shutil.rmtree(extracted_dir)
      print(f"Removed extracted directory: {extracted_dir}")
    except Exception as e:
      print(f"Warning: Could not remove directory {extracted_dir}: {e}")
  
  # Remove assembly_data_report.jsonl if it exists
  report_path = os.path.join(work_dir, "ncbi_dataset", "data", "assembly_data_report.jsonl")
  if os.path.exists(report_path):
    try:
      os.remove(report_path)
      print(f"Removed assembly report: {report_path}")
    except Exception as e:
      print(f"Warning: Could not remove assembly report {report_path}: {e}")
