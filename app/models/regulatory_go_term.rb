# A GO biological process over-represented among a factor's targets
# (RegulatoryData::GoEnrichment); p_adjusted is Benjamini-Hochberg.
class RegulatoryGoTerm < ApplicationRecord
  belongs_to :genome
end
