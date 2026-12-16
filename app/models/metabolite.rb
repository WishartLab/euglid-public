class Metabolite < ApplicationRecord
  has_many :metabolomes, dependent: :destroy
  has_many :genomes, through: :metabolomes

  has_many :gene_metabolites, dependent: :destroy
  has_many :genes, through: :gene_metabolites

  validates :euklid_id, presence: true, uniqueness: true
end
