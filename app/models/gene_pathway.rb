class GenePathway < ApplicationRecord
  belongs_to :gene
  belongs_to :pathway

  validates :gene_id, uniqueness: { scope: :pathway_id }
end
