# A transcription factor's DNA-binding-domain family from CIS-BP; see
# RegulatoryData::CisbpImporter.
class RegulatoryFactorFamily < ApplicationRecord
  MOTIF_STATUSES = %w[direct inferred none].freeze

  belongs_to :genome

  validates :ncbi_gene_id, :name, :family, :source_id, :source_db, presence: true
  validates :motif_status, inclusion: { in: MOTIF_STATUSES }
end
