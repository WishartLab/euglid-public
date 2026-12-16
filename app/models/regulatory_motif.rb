# A JASPAR motif for a transcription factor in one genome
# (RegulatoryData::MotifImporter); pfm is { "A" => [...], "C" => [...], ... }.
class RegulatoryMotif < ApplicationRecord
  belongs_to :genome
end
