# The annotation payload (consequence, frequency, predictors, conservation,
# phenotype) for an allele. Long-tail fields as jsonb so a lab's export carries any
# columns without a migration. For external-table ingest the values are scoped to
# the run; a shared native cache (analysis_run NULL) joins the same table later.
class AlleleAnnotation < ApplicationRecord
  belongs_to :allele
  belongs_to :analysis_run, optional: true

  MATCH_INGEST = "ingest".freeze
  MATCH_EXACT_NORMALIZED = "exact_normalized".freeze
  # The copy-number sources match a *region*, not an allele: 50% reciprocal
  # overlap in a matched direction. Recorded distinctly because the receipt is a
  # reproducibility contract, and "this variant is in gnomAD" and "something 50%
  # like it is in gnomAD" are not the same claim.
  MATCH_RECIPROCAL_OVERLAP = "reciprocal_overlap".freeze
  NATIVE_SOURCE = "euglid_native_v1".freeze

  validates :source_key, presence: true
  validates :allele_id, uniqueness: { scope: [ :analysis_run_id, :source_key ] }
end
