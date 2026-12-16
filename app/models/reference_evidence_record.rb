class ReferenceEvidenceRecord < ApplicationRecord
  validates :source, :record_key, presence: true
  validates :record_key, uniqueness: { scope: :source }

  scope :for_genes, ->(symbols) { where(gene_symbol: Array(symbols)) }
  scope :for_variations, ->(ids) { where(variation_id: Array(ids)) }
end
