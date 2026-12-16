# A request for an other-eukaryote variant bundle (C6), taken on genome pages
# until 2026-11-26. `rake variants:references:add_all` now builds a bundle for
# every complete genome, so no new requests are recorded; the counts stay for
# `rake variants:references:requests`, and add_all builds the asked-for genomes
# first. VariantReferencePrepareJob still marks a request fulfilled.
class VariantReferenceRequest < ApplicationRecord
  STATUSES = %w[requested building fulfilled declined].freeze

  belongs_to :genome

  validates :status, inclusion: { in: STATUSES }
end
