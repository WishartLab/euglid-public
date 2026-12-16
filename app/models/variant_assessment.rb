# The researcher's own classification of an allele. EUGLID records, never computes.
# Immutable history: a change is a new row pointing at the one it supersedes.
#
# This is the authoritative half of "suggest + human confirms". AcmgEvidence
# proposes criteria from the annotations; nothing downstream reads that as a
# finding. What a reviewer confirmed, and what they concluded, lives here.
class VariantAssessment < ApplicationRecord
  PATHOGENIC        = "pathogenic".freeze
  LIKELY_PATHOGENIC = "likely_pathogenic".freeze
  VUS               = "vus".freeze
  LIKELY_BENIGN     = "likely_benign".freeze
  BENIGN            = "benign".freeze
  CLASSIFICATIONS   = [ PATHOGENIC, LIKELY_PATHOGENIC, VUS, LIKELY_BENIGN, BENIGN ].freeze

  # Table 5's vocabulary is not this table's vocabulary — it says
  # "uncertain_significance" where a report says "VUS". Spelled out rather than
  # left to a coincidence of naming, because the day they stop matching by
  # accident is the day a combined class silently fails to map and the assessment
  # records something else.
  FROM_COMBINER = {
    pathogenic: PATHOGENIC, likely_pathogenic: LIKELY_PATHOGENIC,
    uncertain_significance: VUS, likely_benign: LIKELY_BENIGN, benign: BENIGN
  }.freeze

  belongs_to :allele
  belongs_to :analysis_run, optional: true
  belongs_to :supersedes, class_name: "VariantAssessment", optional: true
  has_one :superseded_by, class_name: "VariantAssessment",
          foreign_key: :supersedes_id, dependent: :nullify

  validates :classification, inclusion: { in: CLASSIFICATIONS }
  validates :author_user_id, presence: true
  validates :asserted_at, presence: true
  validate :criteria_are_acmg_codes

  # The live assessments: those not yet superseded by a newer one.
  scope :current, -> { where.missing(:superseded_by) }

  # The live call for one allele *in one run*. Scoped to the run because the same
  # allele in a different patient is a different question — a variant benign in
  # one proband is not thereby benign in the next — so a second run's assessment
  # does not supersede the first's, and both stay current.
  scope :current_for, ->(allele_id, run_id) {
    current.where(allele_id: allele_id, analysis_run_id: run_id)
  }

  # What Table 5 makes of the criteria this reviewer confirmed. Not necessarily
  # `classification`: ACMG expects a curator to depart from the table, and the
  # endpoint that writes these rows requires a rationale when they do.
  def combined = AcmgCombiner.from_codes(criteria)

  # The reviewer overruled the arithmetic. Worth surfacing wherever the
  # assessment is shown — a departure from Table 5 is a claim about the case,
  # not a rounding difference.
  def overrides_combination?
    FROM_COMBINER[combined.classification] != classification
  end

  private

  # A code this system does not recognise contributes nothing to `combined`, so
  # storing it would let a reviewer believe they had recorded evidence that in
  # fact vanished into a string array. Rejecting the write is the only way they
  # find out.
  def criteria_are_acmg_codes
    bad = Array(criteria).reject { |code| AcmgCombiner.recognized?(code) }
    return if bad.empty?

    errors.add(:criteria, "not ACMG/AMP evidence codes: #{bad.join(', ')}")
  end
end
