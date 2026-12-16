"""
UniProt API service for fetching gene and protein data.

This service replaces the NCBI datasets API for gene data collection
and provides richer protein annotation from UniProt's comprehensive database.

UniProt REST API Documentation: https://www.uniprot.org/help/api
"""

import requests
import time
from typing import Dict, List, Optional, Any
from xml.etree import ElementTree as ET
from tools import uniprot_rest
from tools.NCBIDatasets import getGenomeSummaryFromNCBI

# UniProt REST API base URL
UNIPROT_BASE_URL = "https://rest.uniprot.org/uniprotkb"
UNIPROT_MAPPING_URL = "https://rest.uniprot.org/idmapping"

# Rate limiting: UniProt allows reasonable request rates
# We'll implement basic rate limiting to be respectful
REQUEST_DELAY = 0.1  # 100ms between requests


def fetch_uniprot_by_accession(protein_accession: str, retries: int = 3) -> Optional[Dict[str, Any]]:
    """
    Fetch UniProt entry by protein accession (RefSeq NP_* or XP_* accession).
    
    Args:
        protein_accession: RefSeq protein accession (e.g., 'NP_000001.1')
        retries: Number of retry attempts for failed requests
        
    Returns:
        Dictionary containing UniProt data, or None if not found
    """
    # Strip version number for UniProt query if present
    accession_base = protein_accession.split('.')[0] if '.' in protein_accession else protein_accession
    
    # Try to map RefSeq accession to UniProt ID first
    uniprot_id = map_refseq_to_uniprot(accession_base)
    
    if not uniprot_id:
        print(f"Could not map {protein_accession} to UniProt ID")
        return None
    
    # Fetch UniProt entry
    url = f"{UNIPROT_BASE_URL}/{uniprot_id}.json"
    
    for attempt in range(retries):
        try:
            time.sleep(REQUEST_DELAY)  # Rate limiting
            response = requests.get(url, timeout=30)
            
            if response.status_code == 200:
                return response.json()
            elif response.status_code == 404:
                print(f"UniProt entry not found for {uniprot_id}")
                return None
            else:
                print(f"UniProt API returned status {response.status_code} for {uniprot_id}")
                
        except requests.RequestException as e:
            print(f"Error fetching UniProt data for {uniprot_id} (attempt {attempt + 1}/{retries}): {e}")
            if attempt < retries - 1:
                time.sleep(2 ** attempt)  # Exponential backoff
            
    return None


def map_refseq_to_uniprot(refseq_accession: str) -> Optional[str]:
    """
    Map RefSeq protein accession to UniProt accession using UniProt's ID mapping service.
    
    Args:
        refseq_accession: RefSeq accession without version (e.g., 'NP_000001')
        
    Returns:
        UniProt accession string or None if mapping failed
    """
    # Submit ID mapping job
    submit_url = f"{UNIPROT_MAPPING_URL}/run"
    
    params = {
        "from": "RefSeq_Protein",
        "to": "UniProtKB",
        "ids": refseq_accession
    }
    
    try:
        time.sleep(REQUEST_DELAY)
        response = requests.post(submit_url, data=params, timeout=30)
        
        if response.status_code != 200:
            print(f"ID mapping submission failed with status {response.status_code}")
            return None
        
        job_id = response.json().get("jobId")
        if not job_id:
            print("No job ID returned from mapping service")
            return None
        
        # Poll for results
        results_url = f"{UNIPROT_MAPPING_URL}/results/{job_id}"
        max_polls = 10
        
        for _ in range(max_polls):
            time.sleep(1)  # Wait before polling
            results_response = requests.get(results_url, timeout=30)
            
            if results_response.status_code == 200:
                results = results_response.json()
                
                # Extract first UniProt ID from results
                if "results" in results and len(results["results"]) > 0:
                    uniprot_id = results["results"][0].get("to")
                    if uniprot_id:
                        return uniprot_id
                        
                print(f"No UniProt mapping found for {refseq_accession}")
                return None
                
            elif results_response.status_code != 303:  # 303 means still processing
                break
        
        print(f"Mapping timed out for {refseq_accession}")
        return None
        
    except requests.RequestException as e:
        print(f"Error mapping RefSeq to UniProt for {refseq_accession}: {e}")
        return None


def fetch_uniprot_by_organism(organism_id: int, limit: int = 500) -> List[Dict[str, Any]]:
    """
    Fetch all reviewed (Swiss-Prot) proteins for a given organism.
    Uses pagination to fetch beyond the 500 per-request limit.
    
    Args:
        organism_id: NCBI Taxonomy ID (e.g., 9606 for human)
        limit: Maximum number of entries to fetch (will paginate if > 500)
        
    Returns:
        List of UniProt entry dictionaries
    """
    import re
    
    # Query for reviewed proteins of this organism
    # UniProt API uses taxonomy_id field (not organism_id)
    query = f"(taxonomy_id:{organism_id}) AND (reviewed:true)"
    
    url = f"{UNIPROT_BASE_URL}/search"
    
    all_results = []
    page_size = 500  # UniProt's max per request
    next_url = None
    
    try:
        while len(all_results) < limit:
            if next_url:
                # Use next URL from Link header
                request_url = next_url
            else:
                # First request
                params = {
                    "query": query,
                    "format": "json",
                    "size": min(page_size, limit - len(all_results))
                }
                request_url = url
            
            time.sleep(REQUEST_DELAY)
            
            if next_url:
                response = requests.get(request_url, timeout=60)
            else:
                response = requests.get(request_url, params=params, timeout=60)
            
            if response.status_code == 200:
                data = response.json()
                results = data.get("results", [])
                
                if not results:
                    break  # No more results
                
                all_results.extend(results)
                
                # Parse Link header for next page
                link_header = response.headers.get("Link", "")
                next_match = re.search(r'<([^>]+)>;\s*rel="next"', link_header)
                
                if next_match and len(all_results) < limit:
                    next_url = next_match.group(1)
                    print(f"Fetched {len(all_results)} UniProt entries, continuing...")
                else:
                    break  # No more pages or reached limit
                    
            else:
                print(f"UniProt search failed with status {response.status_code}")
                print(f"URL: {response.url}")
                print(f"Response: {response.text[:500]}")
                break
        
        print(f"Fetched total of {len(all_results)} UniProt entries")
        return all_results
            
    except requests.RequestException as e:
        print(f"Error fetching organism proteins from UniProt: {e}")
        return all_results  # Return what we got so far


def _kind(value: Optional[str]) -> str:
    """One spelling for UniProt comment and feature types.

    The REST JSON spells them as words ("CATALYTIC ACTIVITY", "Active site",
    "Transmembrane"); the flat file uses keys ("CATALYTIC_ACTIVITY", "ACT_SITE",
    "TRANSMEM"). Comparing against the keys alone silently drops every
    multi-word comment type and every feature type the JSON carries.
    """
    return (value or "").strip().upper().replace(" ", "_")


# Feature types drawn as regions of the protein. The REST JSON and flat-file
# spellings of the same type both appear so either input parses.
_DOMAIN_FEATURES = {"DOMAIN", "ZINC_FINGER", "ZN_FING", "REPEAT", "DNA_BINDING", "DNA_BIND"}
_ACTIVE_SITE_FEATURES = {"ACTIVE_SITE", "ACT_SITE"}
_BINDING_SITE_FEATURES = {"BINDING_SITE", "BINDING"}
_TRANSMEMBRANE_FEATURES = {"TRANSMEMBRANE", "TRANSMEM"}


def _span(location: Dict[str, Any]):
    """(start, end) of a feature; either is None when UniProt marks it unknown."""
    return (location.get("start") or {}).get("value"), (location.get("end") or {}).get("value")


def _entry_name(xref: Dict[str, Any]) -> Optional[str]:
    """The human-readable name UniProt ships with a Pfam or InterPro match."""
    for prop in xref.get("properties", []):
        if prop.get("key") == "EntryName":
            return prop.get("value")
    return None


def parse_uniprot_entry(entry: Dict[str, Any]) -> Dict[str, Any]:
    """
    Parse a UniProt JSON entry into a simplified dictionary with relevant fields.

    Args:
        entry: Raw UniProt JSON entry

    Returns:
        Dictionary with extracted and formatted data. Feature positions are on
        the entry's canonical isoform (`canonical_isoform`); `refseq_isoforms`
        says which UniProt isoform each cross-referenced RefSeq protein is.
    """
    # Extract primary accession
    accession = entry.get("primaryAccession", "")
    
    # Extract protein names
    protein_name = ""
    protein_name_full = ""
    if "proteinDescription" in entry:
        desc = entry["proteinDescription"]
        if "recommendedName" in desc:
            protein_name = desc["recommendedName"].get("fullName", {}).get("value", "")
        elif "submissionNames" in desc and len(desc["submissionNames"]) > 0:
            protein_name = desc["submissionNames"][0].get("fullName", {}).get("value", "")
        
        # Alternative names
        if "alternativeNames" in desc and len(desc["alternativeNames"]) > 0:
            protein_name_full = protein_name + " (" + ", ".join([
                alt.get("fullName", {}).get("value", "") 
                for alt in desc["alternativeNames"] 
                if "fullName" in alt
            ]) + ")"
        else:
            protein_name_full = protein_name
    
    # Extract gene name
    gene_name = ""
    gene_synonyms = []
    if "genes" in entry and len(entry["genes"]) > 0:
        gene = entry["genes"][0]
        if "geneName" in gene:
            gene_name = gene["geneName"].get("value", "")
        if "synonyms" in gene:
            gene_synonyms = [syn.get("value", "") for syn in gene["synonyms"]]
    
    # Extract function/description
    function = ""
    pathway = []
    catalytic_activity = []
    subunit_structure = ""
    tissue_specificity = ""
    disease_association = []
    canonical_isoform = None
    
    if "comments" in entry:
        for comment in entry["comments"]:
            comment_type = _kind(comment.get("commentType"))
            
            if comment_type == "FUNCTION":
                function = " ".join([text.get("value", "") for text in comment.get("texts", [])])
            
            elif comment_type == "PATHWAY":
                for text in comment.get("texts", []):
                    pathway.append(text.get("value", ""))
            
            elif comment_type == "CATALYTIC_ACTIVITY":
                reaction = comment.get("reaction", {})
                if "name" in reaction:
                    # reactionCrossReferences mixes the reaction itself
                    # (RHEA:10596), its compound slots (RHEA-COMP:10136) and the
                    # ChEBI participants.
                    xrefs = reaction.get("reactionCrossReferences", [])
                    rhea_id = next((x.get("id") for x in xrefs
                                    if x.get("database") == "Rhea" and str(x.get("id", "")).startswith("RHEA:")), None)
                    catalytic_activity.append({
                        "reaction": reaction.get("name"),
                        "ec": reaction.get("ecNumber"),
                        "rhea_id": rhea_id,
                        "chebi_ids": [x.get("id") for x in xrefs if x.get("database") == "ChEBI"],
                    })
            
            elif comment_type == "SUBUNIT":
                for text in comment.get("texts", []):
                    subunit_structure = text.get("value", "")
                    break
            
            elif comment_type == "TISSUE_SPECIFICITY":
                for text in comment.get("texts", []):
                    tissue_specificity = text.get("value", "")
                    break
            
            elif comment_type == "DISEASE":
                disease_name = comment.get("disease", {}).get("diseaseId", "")
                if disease_name:
                    disease_association.append(disease_name)

            elif comment_type == "ALTERNATIVE_PRODUCTS":
                # The "Displayed" isoform is the sequence every feature
                # position in this entry is numbered on.
                for isoform in comment.get("isoforms", []):
                    if isoform.get("isoformSequenceStatus") == "Displayed" and isoform.get("isoformIds"):
                        canonical_isoform = isoform["isoformIds"][0]
    
    # Extract keywords as list of strings
    keywords = []
    if "keywords" in entry:
        keywords = [kw.get("name", "") for kw in entry["keywords"]]
    
    # Extract subcellular location
    subcellular_location = []
    if "comments" in entry:
        for comment in entry["comments"]:
            if _kind(comment.get("commentType")) == "SUBCELLULAR_LOCATION":
                # A comment can be scoped to one isoform ("Isoform 2"); say so
                # rather than attribute its location to the whole protein.
                scope = comment.get("molecule")
                for loc in comment.get("subcellularLocations", []):
                    value = (loc.get("location") or {}).get("value")
                    if value:
                        label = f"{value} ({scope})" if scope else value
                        if label not in subcellular_location:
                            subcellular_location.append(label)
    
    # Extract protein families
    protein_families = []
    if "comments" in entry:
        for comment in entry["comments"]:
            if _kind(comment.get("commentType")) == "SIMILARITY":
                for text in comment.get("texts", []):
                    protein_families.append(text.get("value", ""))
    
    # Extract domains and sites
    domains = []
    active_sites = []
    binding_sites = []
    if "features" in entry:
        for feature in entry["features"]:
            feat_type = feature.get("type")
            description = feature.get("description", "")
            location = feature.get("location", {})
            
            kind = _kind(feat_type)
            start, end = _span(location)

            if kind in _DOMAIN_FEATURES:
                # UniProt numbers a family's repeats ("1".."16" on SLA1) or calls
                # one "Approximate"; alone on a card those read as noise.
                name = description
                if kind == "REPEAT" and not any(ch.isalpha() for ch in description):
                    name = f"Repeat {description}".strip()
                elif kind == "REPEAT" and description.lower() == "approximate":
                    name = "Repeat (approximate)"
                # `type` keeps UniProt's own label ("Zinc finger", "Repeat") so
                # the card can tell a RING finger from a Pfam-style domain.
                domains.append({
                    "name": name,
                    "type": feat_type,
                    "start": start,
                    "end": end
                })
            elif kind in _ACTIVE_SITE_FEATURES:
                active_sites.append({
                    "description": description,
                    "position": start
                })
            elif kind in _BINDING_SITE_FEATURES:
                # The JSON names the bound ligand in `ligand` and leaves the
                # description empty; a site can span several residues.
                ligand = feature.get("ligand") or {}
                ligand_id = ligand.get("id")
                binding_sites.append({
                    "description": ligand.get("name") or description,
                    "ligand_id": ligand_id.split(":", 1)[1] if ligand_id and ligand_id.startswith("ChEBI:") else ligand_id,
                    "start": start,
                    "end": end
                })
    
    # Extract transmembrane regions
    transmembrane = []
    signal_peptide = None
    if "features" in entry:
        for feature in entry["features"]:
            feat_type = feature.get("type")
            location = feature.get("location", {})
            
            kind = _kind(feat_type)
            start, end = _span(location)

            if kind in _TRANSMEMBRANE_FEATURES:
                transmembrane.append({
                    "start": start,
                    "end": end
                })
            elif kind == "SIGNAL":
                signal_peptide = {
                    "start": start,
                    "end": end
                }
    
    # Extract sequence
    sequence = entry.get("sequence", {}).get("value", "")
    sequence_length = entry.get("sequence", {}).get("length", 0)
    molecular_weight = entry.get("sequence", {}).get("molWeight", 0)
    
    # Extract database cross-references
    refseq_ids = []
    refseq_isoforms = {}
    gene_ids = []
    pdb_ids = []
    interpro_ids = []
    interpro = []
    pfam_ids = []
    pfam = []
    
    if "uniProtKBCrossReferences" in entry:
        for xref in entry["uniProtKBCrossReferences"]:
            db_type = xref.get("database")
            xref_id = xref.get("id")
            
            if db_type == "RefSeq":
                refseq_ids.append(xref_id)
                # Which UniProt isoform this RefSeq protein is. Absent when the
                # entry describes a single sequence.
                refseq_isoforms[xref_id] = xref.get("isoformId")
            elif db_type == "GeneID":
                gene_ids.append(xref_id)
            elif db_type == "PDB":
                pdb_ids.append(xref_id)
            elif db_type == "InterPro":
                interpro_ids.append(xref_id)
                interpro.append({"id": xref_id, "name": _entry_name(xref)})
            elif db_type == "Pfam":
                pfam_ids.append(xref_id)
                pfam.append({"id": xref_id, "name": _entry_name(xref)})

    # Without alternative products the entry has one sequence, the canonical
    # one, so every RefSeq protein it cross-references is that sequence.
    if canonical_isoform is None:
        canonical_isoform = accession or None
        refseq_isoforms = {refseq: isoform or canonical_isoform for refseq, isoform in refseq_isoforms.items()}
    
    # Extract GO terms
    go_biological_process = []
    go_cellular_component = []
    go_molecular_function = []
    
    if "uniProtKBCrossReferences" in entry:
        for xref in entry["uniProtKBCrossReferences"]:
            if xref.get("database") == "GO":
                go_id = xref.get("id")
                properties = xref.get("properties", [])
                
                values = {prop.get("key"): prop.get("value", "") for prop in properties}
                term = values.get("GoTerm", "")
                # "IDA:UniProtKB" is the evidence code and who assigned it; IEA
                # marks an electronic annotation, which is shown as such.
                code, _, assigned_by = values.get("GoEvidenceType", "").partition(":")
                item = {"id": go_id, "term": term[2:], "evidence_code": code or None, "assigned_by": assigned_by or None}
                # The aspect prefix says which of the three lists the term is in
                if term.startswith("P:"):
                    go_biological_process.append(item)
                elif term.startswith("C:"):
                    go_cellular_component.append(item)
                elif term.startswith("F:"):
                    go_molecular_function.append(item)
    
    # Extract EC numbers (enzyme classification)
    ec_numbers = []
    if "proteinDescription" in entry:
        desc = entry["proteinDescription"]
        if "recommendedName" in desc and "ecNumbers" in desc["recommendedName"]:
            ec_numbers = [ec.get("value", "") for ec in desc["recommendedName"]["ecNumbers"]]
    
    # Extract protein existence level (evidence quality)
    protein_existence = entry.get("proteinExistence", "")
    
    return {
        "uniprot_accession": accession,
        "protein_name": protein_name,
        "protein_name_full": protein_name_full,
        "gene_name": gene_name,
        "gene_synonyms": gene_synonyms,
        "function": function,
        "pathway": pathway,
        "catalytic_activity": catalytic_activity,
        "subunit_structure": subunit_structure,
        "tissue_specificity": tissue_specificity,
        "disease_association": disease_association,
        "keywords": keywords,
        "subcellular_location": subcellular_location,
        "protein_families": protein_families,
        "domains": domains,
        "active_sites": active_sites,
        "binding_sites": binding_sites,
        "transmembrane_regions": transmembrane,
        "signal_peptide": signal_peptide,
        "sequence": sequence,
        "sequence_length": sequence_length,
        # UniParc's identity key for the canonical sequence, with the length.
        "sequence_crc64": entry.get("sequence", {}).get("crc64"),
        "molecular_weight": molecular_weight,
        "refseq_ids": refseq_ids,
        "pdb_ids": pdb_ids,
        "interpro_ids": interpro_ids,
        "pfam_ids": pfam_ids,
        "go_biological_process": go_biological_process,
        "go_cellular_component": go_cellular_component,
        "go_molecular_function": go_molecular_function,
        "ec_numbers": ec_numbers,
        "protein_existence": protein_existence,
        "reviewed": "Swiss-Prot" in entry.get("entryType", ""),
        "canonical_isoform": canonical_isoform,
        "refseq_isoforms": refseq_isoforms,
        "gene_ids": gene_ids,
        "pfam": pfam,
        "interpro": interpro
    }


# The sections parse_uniprot_entry reads, as UniProtKB return fields. Asking for
# these alone cuts an entry to about a quarter (EGFR: 122 KB against 454 KB), and
# `sequence` brings the CRC64 the sequence join matches on.
ENTRY_FIELDS = (
    "accession", "reviewed", "protein_name", "gene_names", "protein_existence", "sequence",
    "cc_function", "cc_catalytic_activity", "cc_pathway", "cc_subunit",
    "cc_tissue_specificity", "cc_disease", "cc_subcellular_location",
    "cc_alternative_products", "cc_similarity",
    "ft_domain", "ft_zn_fing", "ft_repeat", "ft_dna_bind", "ft_act_site", "ft_binding",
    "ft_transmem", "ft_signal",
    "xref_refseq", "xref_geneid", "xref_pfam", "xref_interpro", "xref_pdb", "go", "ec", "keyword",
)

# Above this many entries a taxon's whole UniProtKB set is not fetched for the
# sequence join: a model organism's 200k TrEMBL fragments and alleles would be
# pulled only to match a proteome its RefSeq/GeneID links already cover.
ALL_ENTRIES_LIMIT = 150_000

# Share of coding genes the RefSeq/GeneID-linked entries must reach before the
# linked set alone is fetched.
LINKED_SHARE = 0.6


def count_entries(query: str) -> int:
    """How many UniProtKB entries a query matches, without fetching them.

    Retried like a page (tools/uniprot_rest.py): this request comes first, and a
    503 from EBI here failed GCF_026914265.1 in the 2026-09-30 refresh.
    """
    _payload, response = uniprot_rest.get_json(f"{UNIPROT_BASE_URL}/search", {"query": query, "size": 0},
                                               label=f"UniProtKB count {query!r}")
    return int(response.headers.get("x-total-results", "0"))


def fetch_entries(query: str, fields=ENTRY_FIELDS) -> tuple[List[Dict[str, Any]], Optional[str]]:
    """Every UniProtKB entry a query matches, read a page at a time.

    Returns the raw JSON entries and the UniProt release they come from. The
    pages are the search endpoint's, 500 entries each, and a page that fails is
    fetched again by itself (tools/uniprot_rest.py): the one-request stream this
    replaced was cut off for human three times in a row. A short read raises;
    it is never passed on as a smaller result.
    """
    entries: List[Dict[str, Any]] = []
    meta = uniprot_rest.fetch_all(
        f"{UNIPROT_BASE_URL}/search",
        {"query": query, "format": "json", "fields": ",".join(fields)},
        label=f"UniProtKB {query!r}",
        on_page=entries.extend,
    )
    return entries, meta["release"]


def fetch_taxon_entries(taxon_id: int, coding_genes: int) -> tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """The UniProtKB entries (Swiss-Prot and TrEMBL) a genome's genes can join.

    Entries linked to RefSeq or GeneID are enough where they cover most coding
    genes (human, mouse, chimp). Where they do not, the taxon's proteome came
    from another gene set and only a sequence match can join it, so every entry
    is fetched, up to ALL_ENTRIES_LIMIT (sorghum: 136 linked, 42,189 in all).
    """
    linked_query = f"(taxonomy_id:{taxon_id}) AND ((database:RefSeq) OR (database:GeneID))"
    all_query = f"(taxonomy_id:{taxon_id})"
    linked = count_entries(linked_query)
    total = count_entries(all_query)
    everything = linked < LINKED_SHARE * coding_genes and total <= ALL_ENTRIES_LIMIT
    query = all_query if everything else linked_query
    entries, release = fetch_entries(query) if (total if everything else linked) else ([], None)
    return entries, {
        "uniprot_query": query,
        "uniprot_linked": linked,
        "uniprot_total": total,
        "uniprot_fetched": len(entries),
        "uniprot_release": release,
    }


def batch_fetch_uniprot_by_accessions(protein_accessions: List[str], batch_size: int = 50) -> Dict[str, Dict[str, Any]]:
    """
    Fetch multiple UniProt entries by their protein accessions.
    Processes in batches to avoid overwhelming the API.
    
    Args:
        protein_accessions: List of RefSeq protein accessions
        batch_size: Number of accessions to process per batch
        
    Returns:
        Dictionary mapping protein accession to parsed UniProt data
    """
    results = {}
    total = len(protein_accessions)
    
    print(f"Fetching UniProt data for {total} proteins...")
    
    for i in range(0, total, batch_size):
        batch = protein_accessions[i:i + batch_size]
        batch_num = (i // batch_size) + 1
        total_batches = (total + batch_size - 1) // batch_size
        
        print(f"Processing batch {batch_num}/{total_batches} ({len(batch)} proteins)...")
        
        for accession in batch:
            entry = fetch_uniprot_by_accession(accession)
            if entry:
                parsed = parse_uniprot_entry(entry)
                results[accession] = parsed
            else:
                # Store None to indicate we tried but failed
                results[accession] = None
        
        # Progress indicator
        print(f"  Completed {min(i + batch_size, total)}/{total} proteins")
    
    successful = sum(1 for v in results.values() if v is not None)
    print(f"Successfully fetched {successful}/{total} proteins from UniProt")
    
    return results


def get_organism_taxonomy_id(accession: str) -> Optional[int]:
    """
    Extract organism taxonomy ID from NCBI genome summary.
    This should be called during genome summary processing.
    
    Args:
        accession: Genome accession number
        
    Returns:
        NCBI Taxonomy ID (integer) or None
    """
    
    try:
        summary = getGenomeSummaryFromNCBI(accession)
        
        if "reports" in summary and len(summary["reports"]) > 0:
            report = summary["reports"][0]
            if "organism" in report and "tax_id" in report["organism"]:
                return int(report["organism"]["tax_id"])
        
        print(f"Could not extract taxonomy ID from genome summary for {accession}")
        return None
        
    except Exception as e:
        print(f"Error getting taxonomy ID for {accession}: {e}")
        return None


# Example usage and testing
if __name__ == "__main__":
    # Test mapping RefSeq to UniProt
    test_accession = "NP_000001"  # Example RefSeq accession
    print(f"Testing mapping for {test_accession}...")
    
    uniprot_id = map_refseq_to_uniprot(test_accession)
    if uniprot_id:
        print(f"  Mapped to UniProt: {uniprot_id}")
        
        # Test fetching UniProt entry
        entry = fetch_uniprot_by_accession(test_accession)
        if entry:
            parsed = parse_uniprot_entry(entry)
            print(f"  Protein name: {parsed['protein_name']}")
            print(f"  Function: {parsed['function'][:100]}..." if parsed['function'] else "  No function data")
            print(f"  Keywords: {', '.join(parsed['keywords'][:5])}")
            print(f"  Domains: {len(parsed['domains'])} found")
    else:
        print("  Mapping failed")
