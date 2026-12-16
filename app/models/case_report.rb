# A run's research report (docs/VARIANT_PIPELINE.md, "Case reports"): one per
# run, with every version ever drafted. Written for research collaborators, not
# as a clinical report.
class CaseReport < ApplicationRecord
  belongs_to :analysis_run
  has_many :versions, -> { order(:number) }, class_name: "CaseReportVersion", dependent: :destroy,
                                              inverse_of: :case_report

  validates :created_by_user_id, presence: true

  # The version being worked on, if any: one not yet approved.
  def open_version = versions.reject(&:approved?).last

  def approved_versions = versions.select(&:approved?)
end
