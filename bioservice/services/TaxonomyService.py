"""
TaxonomyService.py

Parses taxonomic lineage strings from UniProt reference proteomes
into hierarchical taxonomy structures for species-based genome selection.

Handles lineage format: "cellular organisms, Eukaryota, Opisthokonta, Fungi, ..."
Extracts standard ranks: kingdom, phylum, class, order, family, genus, species
"""

import re
from typing import Dict, Optional, List, Tuple


class TaxonomyService:
    """Service for parsing and working with taxonomic lineage data."""
    
    # Standard taxonomic ranks in order (not all lineages have all ranks)
    STANDARD_RANKS = [
        'kingdom', 'subkingdom', 'phylum', 'subphylum', 'superclass',
        'class', 'subclass', 'infraclass', 'superorder', 'order', 
        'suborder', 'infraorder', 'superfamily', 'family', 'subfamily',
        'tribe', 'subtribe', 'genus', 'subgenus', 'species', 'subspecies'
    ]
    
    # Known major taxonomic groups for identifying rank levels
    KINGDOM_MARKERS = ['Fungi', 'Metazoa', 'Viridiplantae', 'Protista']
    PHYLUM_MARKERS = ['Chordata', 'Arthropoda', 'Ascomycota', 'Basidiomycota', 'Streptophyta']
    CLASS_MARKERS = ['Mammalia', 'Aves', 'Insecta', 'Saccharomycetes', 'Sordariomycetes']
    ORDER_MARKERS = ['Primates', 'Rodentia', 'Carnivora', 'Diptera', 'Saccharomycetales']
    
    @staticmethod
    def parse_lineage(lineage_string: str) -> Dict[str, str]:
        """
        Parse a taxonomic lineage string into structured taxonomy dictionary.
        
        Args:
            lineage_string: Comma-separated lineage like "cellular organisms, Eukaryota, ..."
        
        Returns:
            Dictionary with keys: kingdom, phylum, class_name, order_name, 
            family, genus, species (values are None if not determinable)
        
        Example:
            Input: "cellular organisms, Eukaryota, Opisthokonta, Metazoa, Eumetazoa, 
                   Bilateria, Deuterostomia, Chordata, Craniata, Vertebrata, Gnathostomata,
                   Teleostomi, Euteleostomi, Sarcopterygii, Dipnotetrapodomorpha, Tetrapoda,
                   Amniota, Mammalia, Theria, Eutheria, Boreoeutheria, Euarchontoglires, 
                   Primates, Haplorrhini, Simiiformes, Catarrhini, Hominoidea, Hominidae, 
                   Homininae, Homo"
            Output: {
                'kingdom': 'Metazoa',
                'phylum': 'Chordata',
                'class_name': 'Mammalia',
                'order_name': 'Primates',
                'family': 'Hominidae',
                'genus': 'Homo',
                'species': None  # Species typically in organism name, not lineage
            }
        """
        taxonomy = {
            'kingdom': None,
            'phylum': None,
            'class_name': None,  # 'class' is reserved keyword
            'order_name': None,   # 'order' is reserved keyword
            'family': None,
            'genus': None,
            'species': None
        }
        
        if not lineage_string:
            return taxonomy
        
        # Split lineage into parts
        parts = [part.strip() for part in lineage_string.split(',')]
        
        # Remove "cellular organisms" and "Eukaryota" (always present)
        filtered_parts = [p for p in parts if p not in ['cellular organisms', 'Eukaryota']]
        
        if not filtered_parts:
            return taxonomy
        
        # Identify major divisions
        # Kingdom level: Opisthokonta, Viridiplantae, Sar, Discoba, Amoebozoa
        if filtered_parts[0] in ['Opisthokonta', 'Viridiplantae', 'Sar', 'Discoba', 'Amoebozoa']:
            major_division = filtered_parts[0]
            filtered_parts = filtered_parts[1:]
        else:
            major_division = None
        
        # For Opisthokonta, next is typically Fungi or Metazoa (actual kingdom)
        if major_division == 'Opisthokonta' and filtered_parts:
            if filtered_parts[0] in ['Fungi', 'Metazoa', 'Filasterea']:
                taxonomy['kingdom'] = filtered_parts[0]
                filtered_parts = filtered_parts[1:]
        elif major_division == 'Viridiplantae':
            taxonomy['kingdom'] = 'Viridiplantae'
        elif major_division in ['Sar', 'Discoba', 'Amoebozoa']:
            taxonomy['kingdom'] = major_division
        
        # Use heuristics to identify standard ranks
        for part in filtered_parts:
            # Phylum level
            if not taxonomy['phylum'] and TaxonomyService._is_phylum_level(part):
                taxonomy['phylum'] = part
            # Class level (typically ending in specific patterns or known classes)
            elif not taxonomy['class_name'] and TaxonomyService._is_class_level(part):
                taxonomy['class_name'] = part
            # Order level
            elif not taxonomy['order_name'] and TaxonomyService._is_order_level(part):
                taxonomy['order_name'] = part
            # Family level (typically ends in -aceae, -idae, -idae)
            elif not taxonomy['family'] and TaxonomyService._is_family_level(part):
                taxonomy['family'] = part
        
        # Genus is typically the second-to-last element (if present)
        # Species is typically last element (but often not in lineage, only in organism name)
        if len(filtered_parts) >= 2:
            # Last element is often genus (or genus+species)
            potential_genus = filtered_parts[-1]
            # Check if it looks like a genus (single word, capitalized, not a higher taxon marker)
            if TaxonomyService._is_genus_level(potential_genus):
                taxonomy['genus'] = potential_genus
        
        return taxonomy
    
    @staticmethod
    def _is_phylum_level(taxon: str) -> bool:
        """Check if taxon name is likely a phylum."""
        phylum_patterns = [
            'Chordata', 'Arthropoda', 'Mollusca', 'Nematoda', 'Platyhelminthes',
            'Ascomycota', 'Basidiomycota', 'Zygomycota', 'Chytridiomycota',
            'Streptophyta', 'Chlorophyta', 'Rhodophyta',
            'Apicomplexa', 'Ciliophora', 'Euglenozoa'
        ]
        # Phyla often end in -ta, -phyta, -mycota
        if taxon in phylum_patterns:
            return True
        if taxon.endswith(('phyta', 'mycota')) and len(taxon) > 8:
            return True
        return False
    
    @staticmethod
    def _is_class_level(taxon: str) -> bool:
        """Check if taxon name is likely a class."""
        class_patterns = [
            'Mammalia', 'Aves', 'Reptilia', 'Amphibia', 'Actinopterygii',
            'Insecta', 'Arachnida', 'Crustacea', 'Gastropoda',
            'Saccharomycetes', 'Sordariomycetes', 'Eurotiomycetes', 'Agaricomycetes',
            'Magnoliopsida', 'Liliopsida'
        ]
        # Classes often end in -ia, -es, -opsida
        if taxon in class_patterns:
            return True
        if taxon.endswith(('mycetes', 'opsida')) and len(taxon) > 8:
            return True
        return False
    
    @staticmethod
    def _is_order_level(taxon: str) -> bool:
        """Check if taxon name is likely an order."""
        order_patterns = [
            'Primates', 'Rodentia', 'Carnivora', 'Artiodactyla', 'Chiroptera',
            'Diptera', 'Lepidoptera', 'Coleoptera', 'Hymenoptera',
            'Saccharomycetales', 'Hypocreales', 'Eurotiales', 'Agaricales',
            'Brassicales', 'Rosales', 'Fabales', 'Poales'
        ]
        # Orders often end in -ales, -a (animals)
        if taxon in order_patterns:
            return True
        if taxon.endswith('ales') and len(taxon) > 6:
            return True
        return False
    
    @staticmethod
    def _is_family_level(taxon: str) -> bool:
        """Check if taxon name is likely a family."""
        # Families typically end in -aceae (plants), -idae (animals), -idae (fungi)
        if taxon.endswith(('aceae', 'idae')) and len(taxon) > 6:
            return True
        return False
    
    @staticmethod
    def _is_genus_level(taxon: str) -> bool:
        """Check if taxon name is likely a genus."""
        # Genus is typically a single capitalized word, not a compound
        # Should not match higher-level taxon patterns
        if ' ' in taxon:
            return False
        if not taxon[0].isupper():
            return False
        if TaxonomyService._is_phylum_level(taxon):
            return False
        if TaxonomyService._is_class_level(taxon):
            return False
        if TaxonomyService._is_order_level(taxon):
            return False
        if TaxonomyService._is_family_level(taxon):
            return False
        # Genus names are typically 3+ characters, single word, capitalized
        if len(taxon) >= 3:
            return True
        return False
    
    @staticmethod
    def extract_species_from_organism(organism_name: str) -> Optional[str]:
        """
        Extract species binomial from organism name field.
        
        Args:
            organism_name: Full organism name like "Homo sapiens (Human)"
        
        Returns:
            Species binomial like "Homo sapiens" or None
        
        Examples:
            "Homo sapiens (Human)" -> "Homo sapiens"
            "Saccharomyces cerevisiae (strain ATCC 204508)" -> "Saccharomyces cerevisiae"
            "Mus musculus (Mouse)" -> "Mus musculus"
        """
        if not organism_name:
            return None
        
        # Extract text before first parenthesis (if present)
        base_name = organism_name.split('(')[0].strip()
        
        # Species binomial is typically first two words (Genus species)
        parts = base_name.split()
        if len(parts) >= 2:
            # Check if both parts start with capital letter (genus) and lowercase (species)
            if parts[0][0].isupper() and len(parts[0]) > 2:
                if parts[1][0].islower() or parts[1][0].isupper():  # species epithet
                    return f"{parts[0]} {parts[1]}"
        
        return None
    
    @staticmethod
    def get_taxonomy_hierarchy(taxonomy: Dict[str, str]) -> List[Tuple[str, str]]:
        """
        Get taxonomy as ordered list of (rank, value) tuples for hierarchical display.
        
        Args:
            taxonomy: Parsed taxonomy dictionary
        
        Returns:
            List of (rank, taxon_name) tuples in hierarchical order
        
        Example:
            [
                ('kingdom', 'Metazoa'),
                ('phylum', 'Chordata'),
                ('class', 'Mammalia'),
                ('order', 'Primates'),
                ('family', 'Hominidae'),
                ('genus', 'Homo')
            ]
        """
        hierarchy = []
        rank_order = ['kingdom', 'phylum', 'class_name', 'order_name', 'family', 'genus', 'species']
        
        for rank in rank_order:
            if taxonomy.get(rank):
                # Use proper display name for 'class_name' and 'order_name'
                display_rank = rank.replace('_name', '')
                hierarchy.append((display_rank, taxonomy[rank]))
        
        return hierarchy
    
    @staticmethod
    def get_common_ancestor(lineage1: str, lineage2: str) -> Optional[str]:
        """
        Find the most specific common ancestor taxon between two lineages.
        
        Args:
            lineage1: First taxonomic lineage string
            lineage2: Second taxonomic lineage string
        
        Returns:
            Most specific common taxon name, or None if no common ancestor
        """
        parts1 = [p.strip() for p in lineage1.split(',')]
        parts2 = [p.strip() for p in lineage2.split(',')]
        
        common_ancestor = None
        for i, (p1, p2) in enumerate(zip(parts1, parts2)):
            if p1 == p2:
                common_ancestor = p1
            else:
                break
        
        return common_ancestor
    
    @staticmethod
    def format_lineage_display(taxonomy: Dict[str, str], full_lineage: str) -> str:
        """
        Format taxonomy for user-friendly display.
        
        Args:
            taxonomy: Parsed taxonomy dictionary
            full_lineage: Complete lineage string
        
        Returns:
            Formatted display string like "Metazoa > Chordata > Mammalia > Primates"
        """
        hierarchy = TaxonomyService.get_taxonomy_hierarchy(taxonomy)
        if hierarchy:
            return ' > '.join([taxon for rank, taxon in hierarchy])
        else:
            # Fallback to abbreviated lineage
            parts = [p.strip() for p in full_lineage.split(',')]
            # Show first 5 interesting parts (skip "cellular organisms", "Eukaryota")
            filtered = [p for p in parts if p not in ['cellular organisms', 'Eukaryota']][:5]
            return ' > '.join(filtered) if filtered else 'Unknown'
