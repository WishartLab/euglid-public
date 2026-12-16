# A metabolic or signalling pathway from SMPDB/PathBank. `smpdb_id` is the
# PathBank accession the gene card links to (https://pathbank.org/view/<id>).
class Pathway < ApplicationRecord
  has_many :gene_pathways, dependent: :destroy
  has_many :genes, through: :gene_pathways
end
