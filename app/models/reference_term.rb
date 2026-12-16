class ReferenceTerm < ApplicationRecord
  validates :ontology, :term_id, presence: true
  validates :term_id, uniqueness: { scope: :ontology }
end
