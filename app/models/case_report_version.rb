require "digest"

# One version of a run's research report, through draft, submission and
# approval by a second reviewer (docs/VARIANT_PIPELINE.md, "Case reports").
#
# The rules are here, not in the controller, so nothing can go round them:
#
# - only the reviewer who drafted a version edits it, and only while it is a
#   draft or has been returned;
# - submitting freezes what the report says (`content`, with its SHA-256), so
#   what the approver reads is what is signed, whatever is re-annotated later;
# - approval, or return with a comment, is by a different reviewer;
# - an approved version never changes. A correction is the next version, which
#   must say why, and a preliminary report cannot follow an approved final one.
class CaseReportVersion < ApplicationRecord
  PRELIMINARY = "preliminary".freeze
  FINAL = "final".freeze
  STAGES = [ PRELIMINARY, FINAL ].freeze
  DRAFT = "draft".freeze
  SUBMITTED = "submitted".freeze
  RETURNED = "returned".freeze
  APPROVED = "approved".freeze
  STATUSES = [ DRAFT, SUBMITTED, RETURNED, APPROVED ].freeze

  # A step the workflow does not allow, with the reason a reviewer reads.
  class NotAllowed < StandardError; end

  belongs_to :case_report, inverse_of: :versions

  validates :number, presence: true, numericality: { greater_than: 0 }
  validates :stage, inclusion: { in: STAGES }
  validates :status, inclusion: { in: STATUSES }
  validates :drafted_by_user_id, presence: true
  validate :amendment_says_why
  validate :no_preliminary_after_final

  def editable? = [ DRAFT, RETURNED ].include?(status)
  def submitted? = status == SUBMITTED
  def approved? = status == APPROVED
  def amendment? = number.to_i > 1

  def drafter?(user) = user.present? && user.id.to_s == drafted_by_user_id.to_s

  def edit!(user, attributes)
    refuse!("Only the reviewer who drafted this version can change it.") unless drafter?(user)
    refuse!("This version is #{status} and can no longer be changed.") unless editable?

    update!(attributes)
  end

  def submit!(user, content)
    refuse!("Only the reviewer who drafted this version can submit it.") unless drafter?(user)
    refuse!("This version is #{status}; only a draft or a returned version can be submitted.") unless editable?
    if finding_allele_ids.empty? && conclusion.blank?
      refuse!("A report needs at least one finding or a conclusion before it is submitted.")
    end

    frozen = JSON.parse(content.to_json)
    update!(status: SUBMITTED, content: frozen, content_sha256: Digest::SHA256.hexdigest(frozen.to_json),
            submitted_at: Time.current)
  end

  def approve!(user)
    refuse!("Only a submitted version can be approved.") unless submitted?
    refuse!("A version is approved by a reviewer other than the one who drafted it.") if drafter?(user)

    update!(status: APPROVED, approved_by_user_id: user.id.to_s, approved_at: Time.current)
  end

  def return!(user, comment)
    refuse!("Only a submitted version can be returned.") unless submitted?
    refuse!("A version is returned by a reviewer other than the one who drafted it.") if drafter?(user)
    refuse!("Say what needs changing when returning a version.") if comment.to_s.strip.empty?

    update!(status: RETURNED, returned_by_user_id: user.id.to_s, returned_at: Time.current,
            return_comment: comment.to_s.strip)
  end

  private

  def refuse!(message) = raise(NotAllowed, message)

  def amendment_says_why
    return unless amendment? && amendment_reason.to_s.strip.empty?

    errors.add(:amendment_reason, "is required: a new version says what it corrects or adds")
  end

  def no_preliminary_after_final
    return unless stage == PRELIMINARY && case_report

    earlier = case_report.versions.select { |v| v.approved? && v.number.to_i < number.to_i }
    errors.add(:stage, "cannot be preliminary after an approved final report") if earlier.any? { |v| v.stage == FINAL }
  end
end
