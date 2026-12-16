class Metabolome < ApplicationRecord
  belongs_to :genome
  belongs_to :metabolite

  validates :genome_id, uniqueness: { scope: :metabolite_id }
end
