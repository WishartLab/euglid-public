class Gene < ApplicationRecord
  belongs_to :genome
  belongs_to :chromosome, optional: true

  # Exon/intron structure from the assembly's GFF3. Absent until the
  # gene-structure enrichment pass has run for this genome.
  has_many :transcripts, dependent: :destroy

  has_many :gene_metabolites, dependent: :destroy
  has_many :metabolites, through: :gene_metabolites

  has_many :gene_pathways, dependent: :destroy
  has_many :pathways, through: :gene_pathways

  has_many :outgoing_regulations,
           class_name: "GeneInteraction",
           foreign_key: :source_gene_id,
           inverse_of: :source_gene,
           dependent: :destroy
  has_many :incoming_regulations,
           class_name: "GeneInteraction",
           foreign_key: :target_gene_id,
           inverse_of: :target_gene,
           dependent: :destroy

  def to_s
    symbol || gene_id&.to_s || locus_tag || "Gene #{id}"
  end
end
