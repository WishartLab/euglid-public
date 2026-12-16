# The protein structures that show one candidate's residue (the evidence
# panel's structure card), resolved by the bioservice's /structures/resolve.
#
# This side decides whether asking is meaningful at all, and says why when it
# is not, instead of sending a request whose answer would be misleading:
#
# * "no_residue": the variant has no protein position. It is not in a coding
#   sequence, or it is not a candidate (ProteinFeatureRunAnnotator resolves
#   residues for candidates only; see EnrichmentScoped).
# * "no_protein": no GRCh38 gene row with a stored protein for its symbol.
# * "other_transcript": the residue is numbered on a transcript other than the
#   gene's stored one (ANNOVAR fell back to the lowest-numbered refGene
#   transcript). Placing that number on the stored protein would put it on a
#   different residue, and a matching amino acid there would be coincidence.
# * "no_uniprot": the gene joined no UniProt entry, which both sources key on.
# * "mismatch": the bioservice found the variant's reference amino acid is not
#   the stored protein's at that residue.
# * "no_structure": neither PDB nor AlphaFold DB places the residue; the
#   bioservice's notes say why (LAMA5's canonical protein is too long for
#   AlphaFold DB, and no PDB entry observed the residue).
# * "resolved": the bioservice's answer, with a same-origin URL for each file.
#
# Only the UniProt accession, the stored reference protein and the residue
# number go to the bioservice; it sends PDBe and AlphaFold DB the accession
# alone. Nothing from the submission's genotypes leaves.
class VariantStructure
  def self.for(run, allele_id) = new(run, allele_id).call

  def initialize(run, allele_id)
    @run = run
    @allele_id = allele_id.to_i
  end

  # nil when the allele is not one of the run's variants.
  def call
    allele = Allele.joins(:run_variants).find_by(id: @allele_id, run_variants: { analysis_run_id: @run.id })
    return nil unless allele

    annotation = RunPayloads.fetch(@run, [ allele.id ])[allele.id] || {}
    variant = variant_json(annotation)
    return refuse("no_residue", variant, NO_RESIDUE) if variant[:position].blank?

    genes = candidate_genes(annotation, allele)
    return refuse("no_protein", variant, "No stored protein for #{variant[:gene_symbol] || 'this gene'} on GRCh38.") if genes.empty?

    gene = gene_for_transcript(genes, variant[:transcript])
    return refuse("other_transcript", variant, other_transcript(variant, genes.first)) unless gene
    return refuse("no_uniprot", variant, "#{gene.symbol} has no UniProt entry, which PDB and AlphaFold DB are keyed on.", gene) if gene.uniprot_accession.blank?

    answer = BioServiceClient.resolve_structure(
      uniprot_accession: gene.uniprot_accession, uniprot_isoform: gene.uniprot_isoform.presence,
      sequence: gene.protein_sequence, position: variant[:position], ref_aa: variant[:ref]
    )
    status = Array(answer["structures"]).empty? ? "no_structure" : "resolved"
    { status: status, variant: variant, gene: gene_json(gene) }.merge(with_urls(answer))
  rescue BioServiceClient::Error => error
    raise if error.is_a?(BioServiceClient::Unavailable) || error.status != 422

    refuse("mismatch", variant, error.detail.presence || "The variant and the stored protein disagree at this residue.", gene)
  end

  NO_RESIDUE = "This variant has no residue position: it is outside a coding sequence, or it was not " \
               "among the candidates whose protein change was resolved.".freeze

  private

  def variant_json(annotation)
    {
      gene_symbol: annotation["gene_symbol"].presence,
      position: annotation["protein_position"].presence&.to_i,
      ref: annotation["protein_ref"].presence,
      alt: annotation["protein_alt"].presence,
      transcript: annotation["protein_transcript"].presence,
      transcript_basis: annotation["protein_transcript_basis"].presence,
      consequence: annotation["vep_consequence"].presence || annotation["effect"].presence,
      hgvsp: annotation["vep_hgvsp"].presence || annotation["dbnsfp_hgvsp"].presence
    }
  end

  # A gene_symbol can name more than one gene ("GENE1;GENE2" where loci overlap);
  # the chromosome keeps a symbol from matching a same-named row elsewhere.
  def candidate_genes(annotation, allele)
    symbols = annotation["gene_symbol"].to_s.split(/[;,]/).map(&:strip).reject(&:blank?)
    return [] if symbols.empty?

    Gene.where(symbol: symbols, chromosome_accession: allele.chromosome_accession)
        .where.not(protein_sequence: [ nil, "" ])
        .order(Arel.sql("uniprot_accession IS NULL"), :id).to_a
  end

  def gene_for_transcript(genes, transcript)
    return genes.first if transcript.blank?

    genes.find { |gene| unversioned(gene.transcript_accession) == unversioned(transcript) }
  end

  def other_transcript(variant, gene)
    "The residue is numbered on #{variant[:transcript]} (#{variant[:transcript_basis] || 'its own transcript'}), " \
      "but the stored #{gene.symbol} protein is #{gene.protein_accession || 'from'} #{gene.transcript_accession}; " \
      "placing that number on it would show a different residue."
  end

  def unversioned(accession) = accession.to_s.split(".").first

  def gene_json(gene) = ProteinStructures.gene_json(gene)

  def refuse(status, variant, reason, gene = nil)
    { status: status, reason: reason, variant: variant, gene: gene && gene_json(gene),
      structures: [], superposition: nil, notes: [], unavailable: [] }
  end

  def with_urls(answer) = ProteinStructures.with_urls(answer)
end
