# The protein structures of one reference gene, whole (the genome viewer's gene
# card), resolved by the bioservice's /structures/resolve with no residue:
# the PDB chain that shows most of the protein and the AlphaFold DB model of it,
# superposed (docs/ARCHITECTURE.md, "Protein structures").
#
# Statuses, as for a variant (VariantStructure), less the residue checks:
#
# * "no_protein": the gene has no stored protein (not protein-coding, or no
#   translation in the annotation).
# * "no_uniprot": the gene joined no UniProt entry, which both sources key on.
#   Most genes of genomes UniProt barely covers land here (strawberry: 0.4%).
# * "no_structure": neither source has the protein; the notes say why.
# * "resolved": the bioservice's answer, with a same-origin URL for each file.
#
# Reference genes are public, and only the UniProt accession reaches PDBe and
# AlphaFold DB, so this needs no authorization beyond the throttle.
class GeneProteinStructure
  def self.for(gene) = new(gene).call

  def initialize(gene)
    @gene = gene
  end

  def call
    return refuse("no_protein", "#{label} has no stored protein.") if @gene.protein_sequence.blank?
    if @gene.uniprot_accession.blank?
      return refuse("no_uniprot", "#{label} has no UniProt entry, which PDB and AlphaFold DB are keyed on.")
    end

    answer = BioServiceClient.resolve_structure(
      uniprot_accession: @gene.uniprot_accession, uniprot_isoform: @gene.uniprot_isoform.presence,
      sequence: @gene.protein_sequence
    )
    status = Array(answer["structures"]).empty? ? "no_structure" : "resolved"
    { status: status, gene: ProteinStructures.gene_json(@gene) }.merge(ProteinStructures.with_urls(answer))
  end

  private

  def label = @gene.symbol.presence || @gene.locus_tag.presence || "This gene"

  def refuse(status, reason)
    { status: status, reason: reason, gene: ProteinStructures.gene_json(@gene),
      structures: [], superposition: nil, notes: [], unavailable: [], pdb_candidates: [] }
  end
end
