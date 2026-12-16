class GeneMetabolite < ApplicationRecord
  belongs_to :gene
  belongs_to :metabolite

  validates :gene_id, uniqueness: { scope: :metabolite_id }
end
