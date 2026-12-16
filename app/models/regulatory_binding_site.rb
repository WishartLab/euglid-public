# Where a transcription factor binds, from TFLink (RegulatoryData::BindingSiteImporter).
# Coordinates are 1-based, inclusive, on the genome's chromosome accession.
class RegulatoryBindingSite < ApplicationRecord
  belongs_to :genome
end
