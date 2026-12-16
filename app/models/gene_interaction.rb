class GeneInteraction < ApplicationRecord
  SOURCE_DBS = %w[tflink tflink_ls trrust yeastract pea_atlas collectri collectri_ortholog go gtrd].freeze

  belongs_to :source_gene, class_name: "Gene"
  belongs_to :target_gene, class_name: "Gene"
  belongs_to :genome

  enum :interaction_type, { activates: "activates", represses: "represses", binds: "binds" }
  # high/medium/low count publications and sources; inferred marks computed
  # links (co-expression) that no experiment or publication reports.
  enum :confidence,       { high: "high", medium: "medium", low: "low", inferred: "inferred" }

  validates :source_db,        presence: true, inclusion: { in: SOURCE_DBS }
  validates :source_record_id, presence: true
  validates :source_gene_id,
            uniqueness: { scope: %i[target_gene_id source_db],
                          message: "edge already exists for this source_db" }
  validate  :source_and_target_differ
  validate  :source_and_target_share_genome

  scope :curated, -> { where(confidence: %w[high medium]) }

  private

  def source_and_target_differ
    return if source_gene_id.blank? || target_gene_id.blank?
    return if source_gene_id != target_gene_id

    errors.add(:target_gene_id, "must differ from source_gene")
  end

  def source_and_target_share_genome
    return if source_gene.nil? || target_gene.nil?
    return if source_gene.genome_id == target_gene.genome_id && source_gene.genome_id == genome_id

    errors.add(:genome_id, "must match both source and target gene genome")
  end
end
