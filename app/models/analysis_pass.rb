# One application of a filter_set to a run at a given ordinal (1 = strictest). Passes
# stack strict -> relaxed; new_variant_count is how many variants this ordinal
# surfaced that no stricter pass did.
class AnalysisPass < ApplicationRecord
  belongs_to :analysis_run
  belongs_to :filter_set

  validates :template, presence: true
  # Scoped by cascade as well as run: a run can carry an SNV cascade and the CNV
  # one, and each numbers its own passes from 1. This mirrors the unique index,
  # which was widened in the same migration — a validation left at the old scope
  # rejects the second cascade's pass 1 before Postgres is ever asked.
  validates :ordinal, presence: true,
            uniqueness: { scope: %i[analysis_run_id template] }

  default_scope { order(:ordinal) }
end
