"""One gene record per annotated locus, built from the assembly's own files.

A `genes` row used to come from the first transcript in NCBI's gene-centric
product report, which is sorted by accession, spans every assembly NCBI
annotates, and ignores MANE; on production 43% of human coding rows described a
non-representative isoform and 3,502 sat on T2T contigs. Here every field of a
record comes from one place:

* **Locus and transcript**: the GFF3 walk (`GFF3GeneStructures`), which marks
  one representative transcript per gene (MANE Select, RefSeq Select, longest
  CDS). For GRCh38, MANE Select comes from MANE's own release summary
  (`tools/MANEService.py`) as well as the GFF3's tags, because the GFF3 leaves
  the tag off where the genome differs from the transcript. The record carries
  that transcript's accessions.
* **Sequences**: that transcript's mRNA from `rna.fna` and its protein from
  `protein.faa`, so the protein, its properties and its accessions agree.
* **UniProt**: Swiss-Prot and TrEMBL entries for the taxon, joined in order of
  certainty: the representative protein as a RefSeq cross-reference; the same
  sequence; the protein with another version; another protein of the gene;
  NCBI's own GeneID -> Swiss-Prot link; the GeneID cross-reference. Reviewed
  entries win within a step. UniProt's feature positions are numbered on its
  canonical isoform, so they are kept only when the representative protein is
  that isoform; names and GO apply to the gene either way.
* **Domains**: InterPro member matches precalculated on the representative
  protein itself (UniParc, keyed by sequence checksum), so their positions are
  exact. One domain per InterPro entry, from the first of Pfam, SMART, CDD and
  PROSITE profiles that matched.
* **GO**: UniProt's terms, with evidence, when a UniProt entry joined; else the
  NCBI gene report's; else InterPro2GO for the protein's InterPro entries,
  which are electronic (IEA).
* **Links out**: the GFF3's Dbxref map, plus what the NCBI gene report adds
  (`report_xrefs`): the nomenclature authority's own ID, Ensembl's gene ID and
  membership of an NCBI Ortholog group. Yeast's GFF3 carries SGD on 58 of
  6,477 loci and human's carries no Ensembl ID; their reports carry both. The
  GFF3 wins where both name a database.
"""
from __future__ import annotations

import logging
from collections import Counter, defaultdict
from typing import Any, Callable, Iterable, Iterator

from services.ProteinCalculations import (
    calculateIsoelectricPoint,
    calculateWeight,
    getGCContent,
    getGCskew,
    getUVAbsorbance,
)
from tools.UniParcService import sequence_key
from tools.UniProtService import parse_uniprot_entry

logger = logging.getLogger(__name__)

# Member databases a displayed domain is taken from, in order of preference.
# The others (Gene3D, SUPERFAMILY, FunFam, PRINTS, SFLD) contribute InterPro
# entries only: structural classifications and fingerprints overlap these.
DOMAIN_DATABASES = ("Pfam", "SMART", "CDD", "PROSITE")
# Whole-protein family classifications, named when UniProt names no family.
FAMILY_DATABASES = ("PANTHER", "PIRSF", "NCBIfam", "HAMAP")

# NCBI gene type for a locus NCBI's gene report did not answer for.
BIOTYPE_GENE_TYPES = {
    "protein_coding": "PROTEIN_CODING",
    "tRNA": "tRNA", "rRNA": "rRNA", "snoRNA": "snoRNA", "snRNA": "snRNA", "scRNA": "scRNA",
}
FAMILY_GENE_TYPES = {
    "PROTEIN_CODING": "PROTEIN_CODING", "PSEUDOGENE": "PSEUDO", "IG_TCR": "OTHER",
    "LNCRNA": "ncRNA", "SMALL_RNA": "ncRNA", "OTHER_RNA": "ncRNA",
}

GO_ASPECT_COLUMNS = {
    "P": "go_biological_processes",
    "F": "go_molecular_functions",
    "C": "go_cellular_components",
}
REPORT_GO_ASPECTS = {
    "biological_processes": "P",
    "molecular_functions": "F",
    "cellular_components": "C",
}


def _unversioned(accession: str | None) -> str | None:
    return accession.split(".", 1)[0] if accession else None


class UniProtIndex:
    """UniProtKB entries for one taxon, indexed for each join step."""

    def __init__(self, entries: Iterable[dict]):
        parsed = [parse_uniprot_entry(entry) for entry in entries]
        # Reviewed first, so that setdefault below keeps Swiss-Prot wherever a
        # key is shared with a TrEMBL entry.
        parsed.sort(key=lambda p: not p.get("reviewed"))
        self.size = len(parsed)
        self.by_accession: dict[str, dict] = {}
        self.by_refseq: dict[str, dict] = {}
        self.by_refseq_base: dict[str, dict] = {}
        self.by_sequence: dict[tuple[str, int], dict] = {}
        self.by_gene_id: dict[str, dict] = {}
        for entry in parsed:
            self.by_accession.setdefault(entry["uniprot_accession"], entry)
            for refseq in entry.get("refseq_ids", []):
                self.by_refseq.setdefault(refseq, entry)
                self.by_refseq_base.setdefault(_unversioned(refseq), entry)
            if entry.get("sequence_crc64") and entry.get("sequence_length"):
                self.by_sequence.setdefault((entry["sequence_crc64"], entry["sequence_length"]), entry)
            for gene_id in entry.get("gene_ids", []):
                self.by_gene_id.setdefault(gene_id, entry)

    def match(self, *, protein: str | None, protein_key: tuple[str, int] | None,
              gene_proteins: Iterable[str], swissprot_links: Iterable[str],
              gene_id: str) -> tuple[dict | None, str | None]:
        """The entry for a gene and the step that found it."""
        if protein and protein in self.by_refseq:
            return self.by_refseq[protein], "refseq"
        if protein_key and protein_key in self.by_sequence:
            return self.by_sequence[protein_key], "sequence"
        if protein and _unversioned(protein) in self.by_refseq_base:
            return self.by_refseq_base[_unversioned(protein)], "refseq"
        for other in gene_proteins:
            entry = self.by_refseq.get(other) or self.by_refseq_base.get(_unversioned(other))
            if entry:
                return entry, "gene_protein"
        for accession in swissprot_links:
            if accession in self.by_accession:
                return self.by_accession[accession], "ncbi_link"
        if gene_id in self.by_gene_id:
            return self.by_gene_id[gene_id], "gene_id"
        return None, None


def _isoform(entry: dict, protein: str | None, protein_key: tuple[str, int] | None) -> str | None:
    """Which UniProt isoform the representative protein is, when known."""
    if protein_key and (entry.get("sequence_crc64"), entry.get("sequence_length")) == protein_key:
        return entry.get("canonical_isoform")
    isoforms = entry.get("refseq_isoforms") or {}
    if protein in isoforms:
        return isoforms[protein]
    base = _unversioned(protein)
    return next((iso for refseq, iso in isoforms.items() if _unversioned(refseq) == base), None)


def interpro_domains(matches: list[dict]) -> list[dict]:
    """One domain per InterPro entry on this protein, with exact positions.

    Unintegrated signatures are left out: they have no InterPro name, and a
    bare `cd16498` tells a reader nothing. PROSITE contributes profiles
    (PS5xxxx) only; its patterns are short motifs InterPro files as sites.
    """
    best: dict[str, tuple[int, dict]] = {}
    for match in matches:
        db = match.get("db")
        if db not in DOMAIN_DATABASES or not match.get("interpro"):
            continue
        if db == "PROSITE" and not str(match.get("id", "")).startswith("PS5"):
            continue
        rank = DOMAIN_DATABASES.index(db)
        if match["interpro"] not in best or rank < best[match["interpro"]][0]:
            best[match["interpro"]] = (rank, match)

    domains = []
    for _, match in best.values():
        for start, end in match.get("locations") or []:
            domains.append({
                "name": match.get("name") or match.get("id"),
                "type": "Domain",
                "start": start,
                "end": end,
                "source": match["db"],
                "accession": match.get("id"),
                "interpro": match["interpro"],
            })
    return sorted(domains, key=lambda d: (d["start"] or 0, d["end"] or 0))


def _overlaps(a: dict, b: dict) -> bool:
    """Whether two regions share at least half of the shorter one."""
    if None in (a.get("start"), a.get("end"), b.get("start"), b.get("end")):
        return False
    shared = min(a["end"], b["end"]) - max(a["start"], b["start"]) + 1
    shorter = min(a["end"] - a["start"], b["end"] - b["start"]) + 1
    return shared * 2 >= shorter


def merge_domains(curated: list[dict], computed: list[dict]) -> list[dict]:
    """UniProt's curated domains, plus InterPro's where UniProt has none.

    Both describe the same regions (UniProt's "BRCT 1" is Pfam's BRCT domain),
    and listing both twice over makes the card read like two proteins.
    """
    merged = [dict(d, source="UniProt") for d in curated]
    merged += [d for d in computed if not any(_overlaps(d, c) for c in curated)]
    return sorted(merged, key=lambda d: (d.get("start") or 0, d.get("end") or 0))


def _go_from_uniprot(entry: dict) -> dict[str, list[dict]]:
    return {
        "go_biological_processes": entry.get("go_biological_process", []),
        "go_molecular_functions": entry.get("go_molecular_function", []),
        "go_cellular_components": entry.get("go_cellular_component", []),
    }


def _go_from_report(report: dict) -> dict[str, list[dict]]:
    go = {column: [] for column in GO_ASPECT_COLUMNS.values()}
    for section, aspect in REPORT_GO_ASPECTS.items():
        for item in (report.get("gene_ontology") or {}).get(section) or []:
            # A NOT qualifier says the gene lacks the function.
            if str(item.get("qualifier", "")).upper().startswith("NOT"):
                continue
            go[GO_ASPECT_COLUMNS[aspect]].append({
                "id": item.get("go_id"),
                "term": item.get("name"),
                "evidence_code": item.get("evidence_code"),
                "assigned_by": "NCBI Gene",
            })
    return go


def report_xrefs(report: dict, gene_id: Any) -> dict[str, str]:
    """Link-out identifiers from an NCBI gene report, keyed as Dbxref keys them.

    The nomenclature authority's ID under the authority's name (`SGD`, `MGI`,
    `FLYBASE`, `ZFIN`, `VGNC`, ...), written exactly as the GFF3 writes the same
    database; the first Ensembl gene ID under `Ensembl`; and, when NCBI places
    the gene in an ortholog group, the gene's own GeneID under `NCBI Ortholog`.
    The group's id names its anchor gene (chicken UNC13A's group is human
    GeneID 23025), but the orthologs page worth linking is the gene's own.
    """
    xrefs: dict[str, str] = {}
    authority = report.get("nomenclature_authority") or {}
    if authority.get("authority") and authority.get("identifier"):
        xrefs[str(authority["authority"])] = str(authority["identifier"])
    ensembl = [e for e in report.get("ensembl_gene_ids") or [] if e]
    if ensembl:
        xrefs["Ensembl"] = str(ensembl[0])
    if any((group or {}).get("method") == "NCBI Ortholog" for group in report.get("gene_groups") or []):
        xrefs["NCBI Ortholog"] = str(gene_id)
    return xrefs


def _go_from_interpro(interpro_ids: Iterable[str], interpro2go: dict[str, list[dict]]) -> dict[str, list[dict]]:
    go = {column: [] for column in GO_ASPECT_COLUMNS.values()}
    seen: set[str] = set()
    for interpro in interpro_ids:
        for term in interpro2go.get(interpro, []):
            if term["id"] in seen:
                continue
            seen.add(term["id"])
            go[GO_ASPECT_COLUMNS[term["aspect"]]].append({
                "id": term["id"], "term": term["term"],
                "evidence_code": "IEA", "assigned_by": "InterPro",
            })
    return go


def _merged(*lists: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(item for items in lists for item in (items or []) if item))


class GeneRecordBuilder:
    """Turns GFF3 loci into `genes` rows. Hold one per genome."""

    def __init__(self, *, rna: Any = None, protein: Any = None,
                 gene_reports: dict[str, dict] | None = None,
                 uniprot: UniProtIndex | None = None,
                 uniparc: dict[tuple[str, int], list[dict]] | None = None,
                 interpro2go: dict[str, list[dict]] | None = None):
        self.rna = rna
        self.protein = protein
        self.gene_reports = gene_reports or {}
        self.uniprot = uniprot
        self.uniparc = uniparc
        self.interpro2go = interpro2go or {}
        self.stats: Counter = Counter()

    def _sequence(self, index: Any, accession: str | None) -> str | None:
        if index is None or not accession or accession not in index:
            return None
        return str(index[accession].seq)

    def record(self, locus: dict, gene_proteins: list[str]) -> dict | None:
        gene_id = locus.get("ncbi_gene_id")
        if not gene_id:
            # A locus with no GeneID has no stable key (see Gene loci in
            # docs/NCBI_REFERENCE_DATA.md): counted, not stored.
            self.stats["skipped_no_gene_id"] += 1
            return None

        family = locus.get("biotype_family")
        coding = family == "PROTEIN_CODING"
        transcript = locus.get("transcript_accession")
        protein_accession = locus.get("protein_accession") if coding else None
        mrna = self._sequence(self.rna, transcript)
        protein = self._sequence(self.protein, protein_accession)
        protein_key = sequence_key(protein) if protein else None
        report = self.gene_reports.get(str(gene_id), {})

        self.stats["records"] += 1
        if coding:
            self.stats["coding"] += 1
            if not protein:
                self.stats["coding_without_protein"] += 1

        entry, method, isoform = None, None, None
        if coding and self.uniprot is not None:
            entry, method = self.uniprot.match(
                protein=protein_accession, protein_key=protein_key,
                gene_proteins=[p for p in gene_proteins if p != protein_accession],
                swissprot_links=report.get("swiss_prot_accessions") or [],
                gene_id=str(gene_id),
            )
            if entry:
                isoform = _isoform(entry, protein_accession, protein_key)
                self.stats[f"uniprot_{method}"] += 1
                self.stats["uniprot_reviewed" if entry.get("reviewed") else "uniprot_unreviewed"] += 1
        positions_valid = bool(entry) and isoform is not None and isoform == entry.get("canonical_isoform")
        if positions_valid:
            self.stats["uniprot_positions"] += 1
        uni = entry or {}

        matches = (self.uniparc or {}).get(protein_key, []) if protein_key else []
        if matches:
            self.stats["interpro_matched"] += 1
        domains = merge_domains(uni.get("domains", []) if positions_valid else [], interpro_domains(matches))
        interpro_ids = _merged((m.get("interpro") for m in matches), uni.get("interpro_ids"))
        pfam_ids = _merged((m.get("id") for m in matches if m.get("db") == "Pfam"), uni.get("pfam_ids"))
        families = uni.get("protein_families") or _merged(
            m.get("name") for m in matches if m.get("db") in FAMILY_DATABASES)

        report_go = _go_from_report(report)
        if entry and any(uni.get(k) for k in ("go_biological_process", "go_molecular_function", "go_cellular_component")):
            go, go_source = _go_from_uniprot(uni), "uniprot"
        elif any(report_go.values()):
            go, go_source = report_go, "ncbi"
        else:
            go = _go_from_interpro(interpro_ids, self.interpro2go)
            go_source = "interpro" if any(go.values()) else None
        if coding and go_source:
            self.stats[f"go_{go_source}"] += 1

        summary = ((report.get("summary") or [{}])[0] or {}).get("description")
        function = uni.get("function")
        gene_function = (f"{summary} | UniProt: {function}" if summary and function
                         else summary or function or None)

        gff_xrefs = locus.get("xrefs") or {}
        xrefs = {**report_xrefs(report, gene_id), **gff_xrefs}
        if len(xrefs) > len(gff_xrefs):
            self.stats["xrefs_from_report"] += 1

        molecular_weight = round(calculateWeight(protein), 2) if protein else None
        biotype = locus.get("biotype")
        return {
            "gene_id": gene_id,
            "chromosome_accession": locus.get("chromosome_accession"),
            "gene_gff_id": locus.get("gene_gff_id"),
            "symbol": locus.get("symbol"),
            "locus_tag": locus.get("locus_tag"),
            "start": locus.get("start"),
            "stop": locus.get("stop"),
            "orientation": locus.get("orientation"),
            "biotype": biotype,
            "biotype_family": family,
            "xrefs": xrefs,
            "gene_type": report.get("type") or BIOTYPE_GENE_TYPES.get(biotype) or FAMILY_GENE_TYPES.get(family, "OTHER"),
            "name": uni.get("protein_name") or locus.get("description") or report.get("description")
                    or locus.get("product") or locus.get("symbol"),
            "protein_name_full": uni.get("protein_name_full") or (locus.get("product") if coding else None),
            "gene_function": gene_function,
            "gene_synonyms": _merged(locus.get("synonyms"), report.get("synonyms"), uni.get("gene_synonyms")),
            "transcript_accession": transcript,
            "protein_accession": protein_accession,
            "nucleotide_sequence": mrna,
            "protein_sequence": protein,
            "gc_content": getGCContent(mrna) if mrna else None,
            "gc_skew": getGCskew(mrna) if mrna else None,
            "molecular_weight": molecular_weight,
            "theoretical_pi": calculateIsoelectricPoint(protein) if protein else None,
            "uv_absorbance": getUVAbsorbance(protein, molecular_weight) if protein else None,
            "uniprot_accession": uni.get("uniprot_accession"),
            "uniprot_reviewed": uni.get("reviewed") if entry else None,
            "uniprot_match": method,
            "uniprot_isoform": isoform,
            "protein_existence": uni.get("protein_existence"),
            "keywords": uni.get("keywords", []),
            "pathway": uni.get("pathway", []),
            "catalytic_activity": uni.get("catalytic_activity", []),
            "subunit_structure": uni.get("subunit_structure") or None,
            "tissue_specificity": uni.get("tissue_specificity") or None,
            "disease_association": uni.get("disease_association", []),
            "subcellular_location": uni.get("subcellular_location", []),
            "protein_families": families,
            "domains": domains,
            # Positioned features on the canonical isoform; empty when the
            # displayed protein is another one.
            "active_sites": uni.get("active_sites", []) if positions_valid else [],
            "binding_sites": uni.get("binding_sites", []) if positions_valid else [],
            "transmembrane_regions": uni.get("transmembrane_regions", []) if positions_valid else [],
            "signal_peptide": uni.get("signal_peptide") if positions_valid else None,
            "pdb_ids": uni.get("pdb_ids", []),
            "interpro_ids": interpro_ids,
            "pfam_ids": pfam_ids,
            "ec_numbers": uni.get("ec_numbers", []),
            **go,
            "gene_placed": True,
        }


def walk_annotation(gff_path: str, *, valid_seqids: Iterable[str] | None,
                    transcript_sink: Callable[[dict], None], stats=None,
                    progress_cb: Callable[[int], None] | None = None,
                    preferred_transcripts: dict[str, str] | None = None) -> tuple[list[dict], dict]:
    """Walk the GFF3 once: every transcript to `transcript_sink`, every locus returned.

    Also returns each locus's coding proteins, keyed by (GeneID, contig), for
    the "another protein of the gene" join step. `preferred_transcripts`
    (GeneID -> accession; MANE Select for GRCh38) picks each gene's
    representative ahead of the GFF3's tags.
    """
    from services.GFF3GeneStructures import iter_gene_structures

    loci: list[dict] = []
    by_key: dict[tuple[str, str], dict] = {}

    def add_locus(locus: dict) -> None:
        # NCBI annotates a few genes in parts on one sequence, each part its own
        # GFF gene with the same GeneID (human LOC124905152 is `gene-LOC124905152`
        # and `gene-LOC124905152-2` on chr22). A gene row is one locus per GeneID
        # per contig, so the parts become one locus spanning them; two rows would
        # collide on that key in one upsert batch.
        key = (locus.get("ncbi_gene_id"), locus.get("chromosome_accession"))
        first = by_key.get(key) if key[0] else None
        if first is None:
            if key[0]:
                by_key[key] = locus
            loci.append(locus)
            return
        merge_locus_parts(first, locus)

    gene_proteins: dict[tuple[str, str], list[str]] = defaultdict(list)
    for record, _ in iter_gene_structures(gff_path, valid_seqids=valid_seqids, progress_cb=progress_cb,
                                          stats=stats, gene_cb=add_locus,
                                          preferred_transcripts=preferred_transcripts):
        transcript_sink(record)
        if record.get("protein_accession") and record.get("ncbi_gene_id"):
            gene_proteins[(record["ncbi_gene_id"], record["chromosome_accession"])].append(
                record["protein_accession"])
    return loci, gene_proteins


def merge_locus_parts(first: dict, part: dict) -> dict:
    """Fold another part of the same gene into `first`, in place.

    The span covers both parts and the transcripts are counted together; the
    first part keeps its identity, and takes the accessions from whichever part
    has a protein when it has none itself.
    """
    starts = [v for v in (first.get("start"), part.get("start")) if v is not None]
    stops = [v for v in (first.get("stop"), part.get("stop")) if v is not None]
    first["start"] = min(starts) if starts else None
    first["stop"] = max(stops) if stops else None
    first["transcript_count"] = (first.get("transcript_count") or 0) + (part.get("transcript_count") or 0)
    if not first.get("protein_accession") and part.get("protein_accession"):
        for field in ("transcript_accession", "protein_accession", "product", "feature_type"):
            first[field] = part.get(field)
    return first


def iter_gene_records(loci: Iterable[dict], gene_proteins: dict[tuple[str, str], list[str]],
                      builder: GeneRecordBuilder) -> Iterator[dict]:
    for locus in loci:
        proteins = gene_proteins.get((locus.get("ncbi_gene_id"), locus.get("chromosome_accession")), [])
        record = builder.record(locus, list(dict.fromkeys(proteins)))
        if record is not None:
            yield record
