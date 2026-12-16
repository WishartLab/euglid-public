"""Request and response models shared by FastAPI endpoints and the Rails client."""
from typing import Any, Literal
from pydantic import BaseModel, Field, model_validator


class SimilarityBuildRequest(BaseModel):
    accession: str
    tsv_path: str
    catalog_path: str


class SimilarityQueryRequest(BaseModel):
    tsv_path: str
    version: str | None = None
    chromosome: str | None = None
    target: str | None = None
    identity: float = Field(default=0, ge=0, le=100, allow_inf_nan=False)
    coverage: float = Field(default=0, ge=0, le=100, allow_inf_nan=False)
    max_evalue: float | None = Field(default=None, ge=0, allow_inf_nan=False)
    gene: str | None = Field(default=None, max_length=150)
    start: int | None = Field(default=None, ge=1)
    stop: int | None = Field(default=None, ge=1)
    offset: int = Field(default=0, ge=0, le=10000000)
    limit: int = Field(default=100, ge=1, le=500)
    hit_id: int | None = Field(default=None, ge=1)
    closest: bool = False


# --- Protein structures (/structures/resolve) ----------------------------------
# UniProt's own accession pattern; an isoform adds "-<n>".
UNIPROT_ACCESSION = r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
UNIPROT_ISOFORM = r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$"


class StructureResolveRequest(BaseModel):
    """A residue of our stored protein (`genes.protein_sequence`), to be shown on
    whichever structures hold it; with no `position`, the whole protein (a gene
    card). Only public identifiers leave the service."""
    uniprot_accession: str = Field(pattern=UNIPROT_ACCESSION)
    uniprot_isoform: str | None = Field(default=None, pattern=UNIPROT_ISOFORM)
    sequence: str = Field(min_length=1, max_length=40000, pattern=r"^[A-Za-z*]+$")
    position: int | None = Field(default=None, ge=1)
    # The variant's reference amino acid, one- or three-letter; refused when our
    # protein has another residue there.
    ref_aa: str | None = Field(default=None, min_length=1, max_length=3)


class StructureResidue(BaseModel):
    check: Literal["match", "mapped"]
    uniprot_position: int            # in the structure's sequence (UniProt numbering)
    chain: str                       # author chain ID
    label_seq_id: int
    auth_seq_id: str
    ins_code: str = ""
    amino_acid: str | None = None
    plddt: float | None = None       # predicted models only
    interpretable: bool | None = None  # pLDDT >= 70


class StructureAgreement(BaseModel):
    """Whole-protein answers: how far the structure's sequence is our protein."""
    identity: float                  # over the residues the alignment pairs
    coverage: float                  # share of our protein paired


class StructureCoverage(BaseModel):
    """The part of our protein a structure shows, in our numbering."""
    first: int
    last: int
    observed: int
    fraction: float


class StructureCandidate(StructureCoverage):
    """A PDB entry ranked for a whole-protein answer, from PDBe's observed ranges."""
    id: str
    chain: str
    method: str | None = None
    resolution: float | None = None
    title: str | None = None


class StructureEntry(BaseModel):
    tier: Literal["experimental", "predicted"]
    source: Literal["pdb", "afdb"]
    id: str
    chain: str
    version: str | None = None
    method: str | None = None
    resolution: float | None = None
    title: str | None = None
    global_plddt: float | None = None
    exact_sequence: bool | None = None
    licence: str
    file: str                        # relative to the structures root
    sha256: str
    fetched_at: str
    pae_file: str | None = None
    candidates: int | None = None    # experimental: entries that observed the residue (or any of the protein)
    residue: StructureResidue | None = None   # None for a whole-protein answer
    agreement: StructureAgreement | None = None   # whole-protein answers
    coverage: StructureCoverage | None = None     # whole-protein experimental chain
    engineered: int | None = None    # whole-protein experimental chain: residues unlike the natural sequence


class StructureFit(BaseModel):
    matrix: list[float] = Field(min_length=16, max_length=16)
    pairs_fit: int
    rmsd_fit: float
    rmsd_shared: float | None = None
    radius: float | None = None


class StructureSuperposition(BaseModel):
    fixed: str
    moving: str
    matrix: list[float] = Field(min_length=16, max_length=16)   # row-major, x' = R x + t
    fit_scope: Literal["neighbourhood", "whole chain"]
    fit_basis: str
    pairs_shared: int
    whole_chain: StructureFit
    neighbourhood: StructureFit | None = None
    pairs_local: int
    rmsd_local: float | None = None
    local_radius: float


class StructureUnavailable(BaseModel):
    source: Literal["pdb", "afdb"]
    error: str


class StructureMutantRequest(BaseModel):
    """One missense substitution, modelled on a cached wild-type structure."""
    template: str = Field(min_length=1, max_length=200, pattern=r"^[A-Za-z0-9_./-]+$")  # under the structures root
    chain: str = Field(min_length=1, max_length=4, pattern=r"^[A-Za-z0-9]+$")
    residue: str = Field(min_length=1, max_length=8)                # author residue number in the template
    ins_code: str = Field(default="", max_length=2)
    ref_aa: str = Field(min_length=3, max_length=3)
    alt_aa: str = Field(min_length=3, max_length=3)
    out_dir: str = Field(min_length=1, max_length=1000)            # inside UPLOADS_DIR
    fingerprint: str = Field(min_length=1, max_length=200)


class StructureMutantResponse(BaseModel):
    fingerprint: str
    protocol: str
    template: dict[str, Any]
    mutation: dict[str, str]
    files: dict[str, str]
    metrics: dict[str, Any]
    parameters: dict[str, Any]
    versions: dict[str, Any]
    seconds: dict[str, float]
    created_at: str


class StructureResolveResponse(BaseModel):
    uniprot_accession: str
    uniprot_isoform: str | None = None
    position: int | None = None        # None: the whole protein
    sequence_md5: str
    structures: list[StructureEntry]   # experimental first, then predicted
    superposition: StructureSuperposition | None = None
    unavailable: list[StructureUnavailable] = []
    notes: list[str] = []
    pdb_candidates: list[StructureCandidate] = []   # whole-protein answers: the best few PDB entries


class ReferenceGenomeRequest(BaseModel):
    job_id: str
    accession: str
    paired_accession: str | None = None
    # Maintenance/backfill mode: build only the three persistent reference
    # artifacts (CGView, similarity and sourmash). The chromosome/gene handoff
    # files used by PipelineArtifactIngester are deliberately not written.
    artifacts_only: bool = False


class GenomeSummaryBatchRequest(BaseModel):
    """A list of assembly accessions to look up metadata for in one NCBI call."""
    accessions: list[str]


class GenomeSummaryBatchItem(BaseModel):
    """Flattened per-accession metadata used by the rake bulk pre-filter."""
    input_accession: str
    found: bool = False
    assembly_level: str | None = None
    current_accession: str | None = None
    paired_accession: str | None = None
    organism_name: str | None = None


class GenomeSummaryBatchResponse(BaseModel):
    items: list[GenomeSummaryBatchItem]


class AssemblyFetchRequest(BaseModel):
    """The assembly a FASTA submission names by accession, to be downloaded to
    zip_path in the job's upload directory."""
    accession: str = Field(pattern=r"^GC[AF]_\d{9}\.\d+$")
    zip_path: str
    # Rails' ceiling on an uncompressed genome, in bases; None for no limit.
    max_sequence_length: int | None = None


class AssemblyFetchResult(BaseModel):
    """success=false is an answer for the submitter: error says why in their
    words, and reason is not_found, too_large or unreachable."""
    success: bool
    zip_path: str | None = None
    organism_name: str | None = None
    assembly_name: str | None = None
    total_sequence_length: int | None = None
    current_accession: str | None = None
    reason: str | None = None
    error: str | None = None


class FileAnnotationRequest(BaseModel):
    job_id: str
    genome_file_path: str
    reference_accession: str | None = None
    # Stream scan statistics as they accumulate and hand the ranked candidates
    # back for Rails to select from and store, instead of selecting the best
    # here. Set only for browser uploads; rake tasks and API callers leave it
    # False.
    precheck: bool = False


class ScanStats(BaseModel):
    """Composition counts from a single streaming pass over an uploaded FASTA.

    Streamed to Rails during the scan (so the browser can show them ticking) and
    returned with the final result. These are exactly the metrics the reference
    pre-filter matches on, which is why they're worth showing the user.
    """
    sequence_length: int
    adenine_count: int
    cytosine_count: int
    thymine_count: int
    guanine_count: int
    contig_count: int
    # Scan position, for a "read 43% of the file" bar. Distinct from pipeline
    # progress, which tracks phase rather than bytes.
    bytes_read: int | None = None
    bytes_total: int | None = None
    complete: bool = False


class MatchCandidate(BaseModel):
    """One scored reference genome offered to the user at the confirmation step.

    ``above_threshold`` is resolved here rather than in Rails: the bioservice
    owns ``settings.actg_similarity_threshold``, and since the threshold no
    longer gates the pipeline it exists purely as this display label.
    """
    rank: int
    accession: str
    # Max containment of the two sketches (0-1), not Jaccard.
    score: float
    above_threshold: bool
    # sourmash's ANI estimate for this pair, or None when the containment is too
    # small for the estimate to mean anything (see
    # ``settings.sourmash_ani_min_containment``). Rails picks the minimap2
    # preset from this and the results page shows it.
    query_containment: float | None = None
    reference_containment: float | None = None
    shared_hashes: int | None = None
    query_hashes: int | None = None
    reference_hashes: int | None = None
    ani_ci_low: float | None = None
    ani_ci_high: float | None = None
    tied_candidates: int | None = None
    score_gap_to_next: float | None = None
    estimated_ani: float | None = None
    genome_name: str | None = None
    common_name: str | None = None
    sequence_length: int | None = None
    # The protein tier (services/protein_tier.py), when no reference was close
    # enough at the DNA level: "protein" when this candidate's place comes from
    # its proteome containment, "dna" when from the DNA score alone. None when
    # the tier did not run.
    ranked_by: str | None = None
    # Share of the reference's proteome k-mers found in the upload's six-frame
    # translation, and the hashes behind it.
    protein_containment: float | None = None
    protein_shared_hashes: int | None = None
    protein_reference_hashes: int | None = None
    # The rank the upload likely shares with this reference ("order") and the
    # reference's taxon at it ("Saccharomycetales"), from its own relatives.
    likely_shared_rank: str | None = None
    likely_shared_taxon: str | None = None


class VcfProcessRequest(BaseModel):
    job_id: str
    vcf_file_path: str


class EukaryoteSource(BaseModel):
    name: str = Field(pattern=r"^[A-Za-z][A-Za-z0-9_]{0,39}$")
    path: str
    version: str = Field(min_length=1)
    assembly_accession: str
    fields: list[str] = Field(min_length=1)
    description: str = ""


class VariantReferencePreparation(BaseModel):
    organism: str = Field(min_length=1)
    taxonomy_id: int = Field(gt=0)
    annotation_provider: str = Field(min_length=1)
    fasta: str
    annotation: str
    annotation_format: Literal["gff3", "gtf22"] = "gff3"
    proteins: str
    sequence_report: str
    # Explicit even for the standard code: supplied manually or from checked NCBI metadata.
    nuclear_code: str = Field(pattern=r"^[A-Za-z][A-Za-z0-9_]*$")
    codon_tables: dict[str, str] = Field(default_factory=dict)
    # Translation tables written into this bundle's own snpeff.config, for NCBI
    # codes the installed SnpEff has no exact table for: name -> SnpEff's
    # `TTT/F, ..., ATG/M+` definition, `+` marking a start codon.
    custom_codon_tables: dict[str, str] = Field(default_factory=dict)
    sources: list[EukaryoteSource] = Field(default_factory=list, max_length=10)


class VariantReferenceImportRequest(BaseModel):
    bundle_id: int = Field(gt=0)
    assembly_accession: str = Field(pattern=r"^GC[AF]_\d{9}\.\d+$")
    # "eva": attach EVA's release for the paired GenBank assembly as a catalogue
    # source (C6), where EVA has one.
    known_variants: Literal["none", "eva"] = "none"


class VariantReferenceImportResult(BaseModel):
    success: bool
    annotation_release: str | None = None
    preparation: VariantReferencePreparation | None = None
    # Whether the EVA catalogue asked for was attached, and if not, why.
    known_variants: str | None = None
    error: str | None = None


class VariantReferencePrepareRequest(BaseModel):
    bundle_id: int = Field(gt=0)
    assembly_accession: str = Field(pattern=r"^GC[AF]_\d{9}\.\d+$")
    annotation_release: str = Field(min_length=1)
    preparation: VariantReferencePreparation


class VariantReferencePrepareResult(BaseModel):
    success: bool
    manifest_path: str | None = None
    digest: str | None = None
    metadata: dict[str, Any] = Field(default_factory=dict)
    error: str | None = None


class EukaryoteVcfRequest(BaseModel):
    job_id: str = Field(pattern=r"^job_[a-f0-9]+$")
    vcf_file_path: str
    bundle_manifest: str
    bundle_digest: str = Field(pattern=r"^[a-f0-9]{64}$")
    sources: list[str] = Field(default_factory=list, max_length=10)
    # Rails' VcfUploadPolicy.eukaryote_max_records; None (an older caller) is no cap.
    max_records: int | None = Field(default=None, ge=1)


class EukaryoteFilters(BaseModel):
    model_config = {"extra": "forbid"}
    contig: str | None = Field(default=None, max_length=200)
    start: int | None = Field(default=None, ge=1)
    end: int | None = Field(default=None, ge=1)
    gene: str | None = Field(default=None, max_length=200)
    impact: Literal["HIGH", "MODERATE", "LOW", "MODIFIER"] | None = None
    # The representative impacts shown, as the results page's legend toggles them:
    # one predicate for the map, the table and the filtered VCF. `impact` above is
    # the older "any transcript" test, kept for saved selections that use it.
    impacts: list[Literal["HIGH", "MODERATE", "LOW", "MODIFIER"]] | None = Field(default=None, min_length=1, max_length=4)
    consequence: str | None = Field(default=None, max_length=200)
    sample: str | None = Field(default=None, max_length=200)
    min_depth: int | None = Field(default=None, ge=0)
    min_gq: int | None = Field(default=None, ge=0)
    pass_only: bool = False


class EukaryoteResultQuery(BaseModel):
    """One read of a published other-eukaryote result (variants.eukaryote_results).
    Each endpoint uses the fields it names; the filters are a saved selection's."""
    model_config = {"extra": "forbid"}
    job_id: str = Field(pattern=r"^job_[a-f0-9]+$")
    manifest_path: str
    filters: EukaryoteFilters = Field(default_factory=EukaryoteFilters)
    page: int | None = Field(default=None, ge=0, le=1_000_000)
    ordinal: int | None = Field(default=None, ge=0)
    abs_start: int | None = Field(default=None, ge=1)
    abs_end: int | None = Field(default=None, ge=1)
    limit: int | None = Field(default=None, ge=1, le=50_000)
    impacts: list[Literal["HIGH", "MODERATE", "LOW", "MODIFIER"]] | None = Field(default=None, max_length=4)
    all_genes: bool = False
    region_contig: str | None = Field(default=None, max_length=200)
    region_start: int | None = Field(default=None, ge=1)
    region_end: int | None = Field(default=None, ge=1)


class EukaryoteExportRequest(BaseModel):
    job_id: str = Field(pattern=r"^job_[a-f0-9]+$")
    manifest_path: str
    selection_id: int = Field(gt=0)
    filters: EukaryoteFilters


class EukaryoteExportResult(BaseModel):
    success: bool
    path: str | None = None
    error: str | None = None


class EukaryoteUpgradeRequest(BaseModel):
    job_id: str = Field(pattern=r"^job_[a-f0-9]+$")
    manifest_path: str


class EukaryoteUpgradeResult(BaseModel):
    success: bool
    manifest_path: str | None = None
    error: str | None = None


class VcfRangeRequest(BaseModel):
    """Query the user's normalized VCF for variants in an absolute-coordinate
    range. ``vcf_file_path`` is the original upload path; the processor derives
    the ``.normalized.vcf.gz`` / ``.manifest.json`` siblings from its stem."""
    vcf_file_path: str
    abs_start: int
    abs_end: int
    max_variants: int = 20000
    types: list[str] | None = None


class VcfDetailsRequest(BaseModel):
    """Fetch full per-variant detail records (incl. genotype/zygosity) for
    specific absolute positions from the user's normalized VCF."""
    vcf_file_path: str
    abs_positions: list[int]


class VcfBuildTableRequest(BaseModel):
    """Build (or rebuild) the researcher table artifact (variants.table.json)
    for a processed submission. Used by Rails when the artifact is missing
    (uploads processed before the table existed)."""
    vcf_file_path: str


class VcfExportRequest(BaseModel):
    """Export the given absolute positions from the user's normalized VCF as a
    valid VCF (original header + matching records)."""
    vcf_file_path: str
    abs_positions: list[int]


class VcfNormalizeInput(BaseModel):
    path: str
    # The pedigree role (Rails' Sample::PEDIGREE_ROLES). Required when several
    # inputs are merged; it also names the per-input file in the work directory.
    role: str | None = Field(default=None, pattern=r"^[a-z_]+$")
    # Copy-number and structural-variant VCFs from the same person (DRAGEN's
    # .cnv.vcf.gz and .sv.vcf.gz, GATK gCNV, Manta, ExpansionHunter, ...), added
    # to the same run. In a merge each file's first sample becomes this input's
    # column; beside a single file their samples are matched to its by name.
    structural_paths: list[str] = Field(default_factory=list, max_length=4)
    # A chrM-only VCF from the same person, or beside a single multi-sample file
    # from the same samples: GATK's mitochondrial mode and TCAG's pipeline write
    # chrM to its own file (`*.mt.vcf.gz`). Plain text, gzip or BGZF. It is joined
    # to `path` before anything else, so every later step sees one file.
    mitochondrial_path: str | None = None


class VcfNormalizeRequest(BaseModel):
    """Request body for POST /process/vcf-normalize.

    One input is split, left-aligned and, with a reference, REF-checked. Several
    are each normalized, then merged into one multi-sample VCF (a trio of
    separately-called files). A gVCF loses its reference blocks, and a trio of
    gVCFs is merged block-aware first. Rails checks every input's genome build
    before it calls this. The result is written to normalization.json in work_dir.
    """
    inputs: list[VcfNormalizeInput] = Field(min_length=1, max_length=3)
    work_dir: str
    # REF is checked against this host's REFERENCE_FASTA_PATH unless another
    # GRCh38 FASTA is named here. A missing reference refuses the request.
    reference: str | None = None
    # False splits without checking REF. Only `rake variants:merge_trio
    # REFERENCE=none` sends it, for files that are already normalized.
    check_ref: bool = True
    # Restricts a merge to one region, for rake runs over a slice of a genome.
    region: str | None = Field(default=None, max_length=200)
    # The build the files were called against. GRCh37 is lifted to GRCh38 with
    # BCFtools/liftover before anything else. Rails sends it only when the
    # submitter asked for the liftover.
    source_build: str = Field(default="GRCh38", pattern=r"^GRCh3[78]$")

    @model_validator(mode="after")
    def _merge_shape(self) -> "VcfNormalizeRequest":
        if len(self.inputs) > 1 and not all(item.role for item in self.inputs):
            raise ValueError("every merged input needs a role")
        if self.region and len(self.inputs) == 1:
            raise ValueError("region applies only to a merge")
        if self.reference and not self.check_ref:
            raise ValueError("a reference was named but check_ref is false")
        if self.source_build != "GRCh38" and not self.check_ref:
            raise ValueError("a liftover needs the GRCh38 reference, so check_ref cannot be false")
        return self


class VcfNormalizeResult(BaseModel):
    success: bool
    # normalization.json in the work directory, when success is true.
    manifest_path: str | None = None
    # Why the request was refused: the submitted files, or no GRCh38 reference here.
    error: str | None = None


class SourmashSignatureRequest(BaseModel):
    """Rebuild a reference's genome.sig from its reference FASTA and its
    proteome.sig from NCBI's proteins (pipelines/sourmash_signature.py)."""
    job_id: str
    accession: str
    reference_fasta_path: str | None = None
    # Tried for the proteins when the assembly's own package has none.
    paired_accession: str | None = None
    # Re-sketch even when genome.sig was sketched from this FASTA and
    # proteome.sig exists. Both are written beside the FASTA.
    force: bool = False


class SourmashSignatureResult(BaseModel):
    job_id: str
    success: bool
    accession: str | None = None
    signature_path: str | None = None
    proteome_signature_path: str | None = None
    error: str | None = None


class GeneStructureRequest(BaseModel):
    """Request body for POST /process/gene-structures.

    Enriches an already-built reference genome with exon/intron structure by
    re-downloading only its GFF3. Nothing in `data/genomes/` changes: the GFF3
    lands in a scratch dir, the parsed transcripts are written to a transient
    `transcripts.jsonl`, and both are removed once Rails has ingested them.
    """
    job_id: str
    accession: str
    # Chromosome accessions Rails actually persisted as CGView contigs. Features
    # on any other seqid (unplaced scaffolds, alt loci, patches) are skipped, so
    # we never emit a transcript pointing at a contig the viewer doesn't have.
    # Empty means "derive assembled molecules from the NCBI sequence report".
    chromosome_accessions: list[str] = Field(default_factory=list)
    taxonomy: str | None = None
    # Rake-driven backfills pass a synthetic job_id with no Job row behind it.
    # Set False there so the pipeline doesn't PATCH progress for a job that
    # doesn't exist (mirrors `ReferenceGenomeRequest.artifacts_only`).
    report_progress: bool = True


class GeneStructureResult(BaseModel):
    job_id: str
    success: bool
    accession: str | None = None
    error: str | None = None
    # Absolute path to the transient NDJSON the Rails ingester streams.
    transcripts_jsonl: str | None = None
    transcripts_written: int = 0
    # ParseStats.as_dict(): reconciliation counts (genes, exons, orphans,
    # malformed lines, unknown seqids) surfaced to the job log.
    stats: dict[str, Any] = Field(default_factory=dict)


class GeneRecordsRequest(BaseModel):
    """Request body for POST /process/gene-records.

    Rebuilds a built genome's gene rows from its own annotation: one record per
    GFF3 locus, its representative transcript's sequences, UniProt and InterPro
    function (services/gene_records.py). Downloads the GFF3 with the transcript
    and protein FASTA only, never the genome FASTA.
    """
    job_id: str
    accession: str
    # The contigs Rails persisted; loci on any other seqid are skipped. Empty
    # means "assembled molecules from the NCBI sequence report".
    chromosome_accessions: list[str] = Field(default_factory=list)
    taxonomy: str | None = None
    # NCBI taxonomy id for the UniProt and UniParc queries. Looked up from the
    # assembly report when Rails has none.
    organism_id: int | None = None
    report_progress: bool = True
    # Replace the map's gene features, protein-coding included, with features
    # built from the same records.
    rewrite_cgview: bool = True


class GeneRecordsResult(BaseModel):
    job_id: str
    success: bool
    accession: str | None = None
    error: str | None = None
    # Transient NDJSON for GeneRecordIngester (one row per locus with a GeneID)
    # and TranscriptArtifactIngester (every transcript).
    genes_jsonl: str | None = None
    genes_written: int = 0
    transcripts_jsonl: str | None = None
    transcripts_written: int = 0
    cgview: dict[str, Any] = Field(default_factory=dict)
    # GFF3 parse counts plus the record builder's: UniProt matches by join
    # step, reviewed/unreviewed, InterPro-matched proteins, GO by source.
    stats: dict[str, Any] = Field(default_factory=dict)
    # Where the function came from: UniProt release, query and entry counts,
    # UniParc entries, InterPro2GO date, NCBI gene reports.
    sources: dict[str, Any] = Field(default_factory=dict)


class TidyMapRequest(BaseModel):
    """Request body for POST /process/tidy-map.

    Brings one stored map to the eukaryote conventions
    (`services.cgview_gene_features.tidy_map`): no GC skew plot or track,
    protein-coding genes under "Protein-coding (+ strand)" and "(− strand)"
    instead of "CDS - FWD" and "CDS - REV", and the legend in the shared
    colours and order. The file is rewritten in place only when something
    changes.
    """
    job_id: str
    accession: str
    # `genomes.cgview_json_path`; must lie under the shared data directory.
    cgview_json_path: str


class SubmissionMapRequest(BaseModel):
    """Request body for POST /process/submission-map.

    Builds the submission map (`services.submission_map`) of a completed FASTA
    result saved before comparisons wrote one, from the artifacts in its upload
    directory. The upload FASTA is gone by then, so the map has no GC plot. A
    map the comparison pipeline wrote is never replaced; one too large to draw
    is fitted in place (`fit_map`).
    """
    job_id: str
    # The job's upload directory; must lie under shared data storage and be
    # named after the job.
    upload_dir: str
    # Rebuild a map an earlier backfill wrote.
    force: bool = False


class SubmissionMapResult(BaseModel):
    job_id: str
    success: bool
    built: bool = False
    # An existing map was too large to draw and was fitted in place.
    fitted: bool = False
    # Why nothing was written: "exists", "built by the pipeline" or "incomplete".
    skipped: str | None = None
    error: str | None = None
    sequences: int = 0
    features: int = 0
    gc_recorded: bool = False


class TidyMapResult(BaseModel):
    job_id: str
    success: bool
    accession: str | None = None
    error: str | None = None
    # The path holds no file: nothing to tidy, and not a failure of the pass.
    missing: bool = False
    changed: bool = False
    plots_removed: int = 0
    tracks_removed: int = 0
    features_relabelled: int = 0
    # Legend entries whose colour changed to the shared one.
    legend_recoloured: int = 0
    legend_before: list[str] = Field(default_factory=list)
    legend_after: list[str] = Field(default_factory=list)


class GeneXrefsRequest(BaseModel):
    """Request body for POST /process/gene-xrefs.

    Re-reads the NCBI gene reports for a built genome's GeneIDs and returns
    their link-out identifiers (`services.gene_records.report_xrefs`) inline,
    for genomes whose gene rows were built before the gene-record pass kept
    them. Gene reports only: no package download, no UniProt, no files.
    """
    job_id: str
    accession: str
    # The GeneIDs of the genome's gene rows, as Rails holds them.
    gene_ids: list[str] = Field(default_factory=list)


class GeneXrefsResult(BaseModel):
    job_id: str
    success: bool
    accession: str | None = None
    error: str | None = None
    # GeneID -> {database: id}, only for GeneIDs whose report adds something.
    xrefs: dict[str, dict[str, str]] = Field(default_factory=dict)
    # requested, reports, genes_with_xrefs, ensembl, ncbi_ortholog, and the
    # count per nomenclature authority.
    stats: dict[str, Any] = Field(default_factory=dict)


class AssemblyMetadataRequest(BaseModel):
    """Request body for POST /process/assembly-metadata.

    Backfills the assembly/annotation metadata and the per-chromosome names,
    roles and molecule types that a reference build now records, for a genome
    built before it did. Two small `datasets summary` calls, no package
    download, no files: the result is returned inline.
    """
    job_id: str
    accession: str
    # Tried when the primary accession has no assembly report (a GCA-built
    # genome, or a RefSeq accession that has since been suppressed).
    paired_accession: str | None = None
    # The contigs Rails persisted. Only sequence-report rows matching one of
    # these (by RefSeq or GenBank accession) are returned; the rest are
    # counted. Empty means "return every row" — fine for a chromosome-level
    # assembly, not for one with hundreds of thousands of scaffolds.
    chromosome_accessions: list[str] = Field(default_factory=list)
    report_progress: bool = False


class AssemblyMetadataResult(BaseModel):
    job_id: str
    success: bool
    accession: str | None = None
    # The accession the report actually came from (primary or paired).
    source_accession: str | None = None
    error: str | None = None
    # `assembly_metadata_from_report` output: assembly_stats / assembly_info /
    # annotation_info / annotation_release.
    genome: dict[str, Any] = Field(default_factory=dict)
    # `normalize_sequence_rows` output, filtered to the requested contigs.
    chromosomes: list[dict[str, Any]] = Field(default_factory=list)
    # Reconciliation counts: report_rows, matched, unmatched_requested.
    stats: dict[str, Any] = Field(default_factory=dict)


class ChromosomePayload(BaseModel):
    chr_accession: str
    sequence_length: int | None = None
    sequence: str | None = None
    # Per-chromosome nucleotide composition. Computed from the sequence at
    # pipeline time so Rails doesn't have to re-scan the text column on read.
    # The Chromosome table has columns with the same names.
    adenine_count: int | None = None
    cytosine_count: int | None = None
    thymine_count: int | None = None
    guanine_count: int | None = None
    meta: dict[str, Any] = Field(default_factory=dict)


class GenePayload(BaseModel):
    gene_id: str | None = None
    symbol: str | None = None
    name: str | None = None
    gene_type: str
    locus_tag: str | None = None
    start: int
    stop: int
    orientation: str
    chromosome_accession: str
    transcript_accession: str | None = None
    protein_accession: str | None = None
    extra: dict[str, Any] = Field(default_factory=dict)


class GenomeSummaryPayload(BaseModel):
    accession_number: str
    genome_name: str | None = None
    common_name: str | None = None
    species: str | None = None
    paired_accession: str | None = None
    message: str | None = None
    sequence_length: str | None = None
    chromosome_count: int = 0
    genes: int = 0
    protein_coding: int = 0
    non_coding: int = 0
    pseudogene: int = 0
    other_genes: int = 0
    # Nucleotide composition (from chromosome sequences). `nucleotide_count` is
    # the count of all non-ACTG bases (N, softmasked lowercase, ambiguity codes).
    adenine_count: int | None = None
    cytosine_count: int | None = None
    thymine_count: int | None = None
    guanine_count: int | None = None
    nucleotide_count: int | None = None
    organism_id: int | None = None
    cgview_json_path: str | None = None
    similarity_tsv_path: str | None = None
    sourmash_signature_path: str | None = None
    proteome_signature_path: str | None = None
    # The bgzip'd per-genome FASTA and its samtools index — where the bases live
    # now that `chromosomes.sequence` has been dropped.
    reference_fasta_path: str | None = None
    reference_fai_path: str | None = None
    reference_fasta_md5: str | None = None
    # Assembly and annotation metadata from the NCBI assembly report (see
    # services/assembly_metadata.py). Stored as jsonb on the genome row;
    # `annotation_release` is the annotation release name, which is what the
    # gene-structure and variant-bundle passes are pinned to.
    assembly_stats: dict[str, Any] = Field(default_factory=dict)
    assembly_info: dict[str, Any] = Field(default_factory=dict)
    annotation_info: dict[str, Any] = Field(default_factory=dict)
    annotation_release: str | None = None
    taxonomy: dict[str, Any] = Field(default_factory=dict)


class PipelineResult(BaseModel):
    """The shape FastAPI returns to Rails after a pipeline finishes."""
    job_id: str
    success: bool
    # A deliberate refusal (e.g. assembly level not eligible) rather than an
    # error: the build never started. Rails treats `skipped` as cancelled, not
    # failed, so it isn't logged/alerted as a pipeline failure.
    skipped: bool = False
    error: str | None = None
    accession: str | None = None
    # Reference match: sourmash similarity of the upload to `accession`.
    # Rails stores it on the Job and shows it on the submission results page.
    similarity_score: float | None = None
    genome: GenomeSummaryPayload | None = None
    chromosomes: list[ChromosomePayload] = Field(default_factory=list)
    genes: list[GenePayload] = Field(default_factory=list)
    artifacts: dict[str, str] = Field(default_factory=dict)
    # The ranking of a `precheck` request, with no reference selected. The
    # name dates from when a person chose. Carries success=True but must NOT
    # be finalized: FileAnnotationJob checks this *before* JobResultFinalizer
    # and has ReferenceSelection store `candidates` and select the first.
    awaiting_confirmation: bool = False
    candidates: list[MatchCandidate] = Field(default_factory=list)
    scan_stats: ScanStats | None = None


class ProgressUpdate(BaseModel):
    progress: int
    current_step: str | None = None
    scan_stats: ScanStats | None = None
    reference_details: dict | None = None


class ComparativeJobRequest(BaseModel):
    """Request body for POST /comparative/jobs.

    `target_accession` and `query_accession` are the user-requested labels —
    the bioservice canonicalises them internally so `(A, B)` and `(B, A)` hit
    the same cached JSON.
    """
    target_accession: str
    query_accession: str
    force_rebuild: bool = False
    debug_keep_intermediates: bool = False
    allow_self_compare: bool = False
    job_id: str | None = None
    # Submission-comparison mode (upload vs matched reference). When
    # `query_fasta_path` is set, the query side is a *local* uploaded FASTA rather
    # than an NCBI accession: the bioservice skips the NCBI download for that side,
    # builds an identity chromosome-name map from its contigs, and writes the
    # result under `out_dir` (the job dir) instead of the accession-pair cache.
    # `query_label` (e.g. "user_<job_id>") labels the upload ring.
    query_fasta_path: str | None = None
    reference_fasta_path: str | None = None
    # samtools .fai for the reference FASTA: contig lengths come from it instead
    # of re-reading gigabytes of reference on every submission. Optional; the
    # FASTA is parsed when it is absent.
    reference_fai_path: str | None = None
    reference_genes_path: str | None = None
    # Protein FASTA of the reference's coding genes for the miniprot track;
    # None when the reference stores no protein sequences.
    reference_proteins_path: str | None = None
    # The reference's sourmash sketch: the contamination screen sets its k-mers
    # aside, as the organism's own sequence. Optional.
    reference_signature_path: str | None = None
    reference_provenance: dict | None = None
    query_label: str | None = None
    out_dir: str | None = None
    pipeline_parameters: dict | None = None


class ComparisonSubmissionRequest(ComparativeJobRequest):
    """Request body for POST /comparative/submissions: a submission comparison
    (``query_fasta_path`` and ``job_id`` required) and which of the Rails job's
    attempts it is. Repeating an attempt changes nothing."""
    attempt: int = 1


class HelixerSubmissionRequest(BaseModel):
    """Request body for POST /helixer/submissions, on the GPU host
    (services/helixer_queue.py): Helixer for one FASTA submission, with the
    lineage model Rails chose from the reference's NCBI lineage. Repeating an
    attempt changes nothing."""
    job_id: str
    attempt: int = 1
    upload_fasta_path: str
    # The job's upload directory, where Helixer's files are written.
    out_dir: str
    lineage: Literal["fungi", "land_plant", "vertebrate", "invertebrate"]
    # Helixer's --species, which prefixes its gene IDs; the job id by default,
    # so the IDs belong to this submission.
    species: str | None = Field(default=None, pattern=r"^[A-Za-z0-9_]{1,64}$")


class HelixerMergeRequest(BaseModel):
    """Request body for POST /process/helixer-merge, on the pipeline host:
    reconcile a finished Helixer prediction with the comparison's transferred
    genes (services/helixer_merge.py)."""
    job_id: str
    # The job's upload directory; must lie under shared data storage and be
    # named after the job.
    upload_dir: str
    upload_fasta_path: str


class HelixerMergeResult(BaseModel):
    job_id: str
    success: bool
    # Counts written to helixer.json's summary.
    summary: dict[str, Any] | None = None
    # helixer.run.json: the build, model, GPU, parameters and run time.
    run: dict[str, Any] | None = None
    artifacts: list[str] = Field(default_factory=list)
    # "malformed_output" (Helixer's GFF3 cannot be read), "missing" (an input
    # is gone) or "error".
    error_kind: str | None = None
    error: str | None = None


class ComparativeJobResponse(BaseModel):
    """Reply to POST /comparative/jobs.

    `status` is `"cached"` when the canonical pair already had JSON on disk,
    `"completed"` when this request built it. The two statuses look the same
    to Rails — both hand back `result_url` for the cached JSON — but the
    distinction is useful for telemetry / debug logs.
    """
    status: str
    cache_key: str
    canonical: list[str]
    requested: list[str]
    result_url: str
    metadata_url: str
    alignment_count: int | None = None
    duration_seconds: float | None = None
    cached: bool = False


# --- Variant annotation -------------------------------------------------------

class AnnotationLocus(BaseModel):
    """One allele to look up. `key` is opaque: the service echoes it back untouched
    and attaches no meaning to it, which is what keeps the relational model on the
    Rails side and out of here."""
    key: Any
    chrom: str
    pos: int
    ref: str
    alt: str
    # The span and its class, for the copy-number source. Optional because every
    # other source ignores them and because a caller that does not model spans
    # must not be forced to invent one: StructuralSource reads their absence as
    # "not a copy-number query", which is the honest reading.
    end_pos: int | None = None
    variant_class: str | None = None


class AnnotateRequest(BaseModel):
    loci: list[AnnotationLocus]
    # Omitted means every source this host can offer.
    sources: list[str] | None = None
    # Logging and receipts only; the service does not look it up.
    run_id: int | None = None
    assembly: str | None = None
    # "rare": the sources outside variants.annotate.FIRST_STAGE are asked only
    # about loci below 1% in gnomAD's exomes and genomes, or in neither, the
    # loci a candidate pass can surface. Each such source records the rule.
    predictors: Literal["all", "rare"] = "all"


class AnnotationResult(BaseModel):
    key: Any
    annotations: dict[str, Any]


class AnnotateResponse(BaseModel):
    results: list[AnnotationResult]
    # Every requested source appears here whether it ran or not, declaring its
    # fields either way — that is what lets the caller record a field as
    # unavailable rather than null when a source could not answer.
    sources: dict[str, Any]


class CatalogStatus(BaseModel):
    name: str
    available: bool
    detail: str


class VariantHealthResponse(BaseModel):
    sources: list[CatalogStatus]
    usable: list[str]


class ExomiserPerson(BaseModel):
    """One person of the run's family, as its PED row."""
    name: str = Field(min_length=1, max_length=200)
    family: str | None = Field(default=None, max_length=200)
    father: str | None = Field(default=None, max_length=200)
    mother: str | None = Field(default=None, max_length=200)
    sex: str | None = Field(default=None, pattern=r"^(male|female)$")
    # None is "not stated", which PED writes as 0: never assumed unaffected.
    affected: bool | None = None


class ExomiserRequest(BaseModel):
    """Request body for POST /variants/exomiser (tools/exomiser.py).

    `vcf_path` is the whole VCF the run was ingested from. The bioservice splits it
    to one ALT per record and writes each record's identity into its ID column
    (tools/exomiser.py), which Exomiser's tables carry back as VCF_ID. `pedigree`
    lists every sample column of that file, and is left empty for a single sample.
    """
    vcf_path: str
    work_dir: str
    proband: str = Field(min_length=1, max_length=200)
    sex: str | None = Field(default=None, pattern=r"^(male|female)$")
    pedigree: list[ExomiserPerson] = Field(default_factory=list, max_length=50)
    hpo_terms: list[str] = Field(min_length=1, max_length=200)


class ExomiserResult(BaseModel):
    success: bool
    # Exomiser's ranked tables and its own HTML report, in work_dir.
    variants_path: str | None = None
    genes_path: str | None = None
    report_path: str | None = None
    log_path: str | None = None
    # The program and data versions, the analysis run, and how long it took.
    receipt: dict | None = None
    # True when this host has no Exomiser: the caller records a skip, not a failure.
    unavailable: bool = False
    error: str | None = None


class HomozygosityRequest(BaseModel):
    """Request body for POST /variants/homozygosity (tools/homozygosity.py): runs
    of homozygosity for the proband, and UPD when both parents are named. The
    names are sample columns of `vcf_path`, which must be indexed."""
    vcf_path: str
    work_dir: str
    proband: str = Field(min_length=1, max_length=200)
    mother: str | None = Field(default=None, max_length=200)
    father: str | None = Field(default=None, max_length=200)


class HomozygosityResult(BaseModel):
    success: bool
    # bcftools roh's regions of 1 Mb or more on chr1-22, with a summary.
    roh: dict | None = None
    # upd's regions, or {"skipped": reason} without both parents or frequencies.
    upd: dict | None = None
    seconds: float | None = None
    error: str | None = None


class RelatednessSample(BaseModel):
    name: str = Field(min_length=1, max_length=200)
    role: str | None = Field(default=None, max_length=40)
    sex: str | None = Field(default=None, max_length=20)


class RelatednessRequest(BaseModel):
    """Request body for POST /variants/relatedness (tools/relatedness.py):
    somalier's relatedness for every pair of `samples`, which are sample columns
    of `vcf_path`, with their declared roles written to its pedigree."""
    vcf_path: str
    work_dir: str
    samples: list[RelatednessSample] = Field(min_length=2, max_length=50)


class RelatednessResult(BaseModel):
    success: bool
    # somalier's pairs.tsv and samples.tsv rows, or None when skipped.
    pairs: list[dict] | None = None
    samples: list[dict] | None = None
    sites: str | None = None
    version: str | None = None
    skipped: str | None = None
    seconds: float | None = None
    error: str | None = None


class DenovoGateRequest(BaseModel):
    """Request body for POST /variants/denovo-gate (tools/denovo_gate.py):
    slivar's de novo test for the run's trio. `samples` are sample columns of
    `vcf_path` with their roles (the proband and both parents) and sex."""
    vcf_path: str
    work_dir: str
    samples: list[RelatednessSample] = Field(min_length=1, max_length=50)


class DenovoGateResult(BaseModel):
    success: bool
    # A table of the records that pass (chrom, pos, ref, alt, and the child
    # each function passed them for), written under work_dir.
    passing_path: str | None = None
    candidates: int | None = None
    passed: int | None = None
    # Parents' reference-block calls given GATK's depths (tools/denovo_gate.py).
    reference_block_calls: int | None = None
    version: str | None = None
    functions: dict | None = None
    config: dict | None = None
    expressions: dict | None = None
    skipped: str | None = None
    seconds: float | None = None
    error: str | None = None


class StructuralRequest(BaseModel):
    """Request body for POST /variants/structural (tools/structural.py): AnnotSV
    over the run's structural records and stranger over the proband's repeat
    calls. `proband` is a sample column of `vcf_path`."""
    vcf_path: str
    work_dir: str
    proband: str = Field(min_length=1, max_length=200)


class StructuralResult(BaseModel):
    success: bool
    # JSONL in work_dir: {"id", "annotsv": {...}, "str": {...}} per record.
    results_path: str | None = None
    # Per tool: what ran (or {"skipped": reason}), with counts; and the seconds.
    receipt: dict | None = None
    error: str | None = None


class ReportPdfRequest(BaseModel):
    """Request body for POST /reports/pdf (tools/report_pdf.py): a case report's
    HTML, written by Rails, and where its PDF goes; both on the shared disk."""
    html_path: str
    pdf_path: str


class ReportPdfResult(BaseModel):
    success: bool
    pdf_path: str | None = None
    # What rendered it ("WeasyPrint 69.0"), its size and time.
    receipt: dict | None = None
    error: str | None = None
