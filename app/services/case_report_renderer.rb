# A case report version as HTML (app/views/case_reports/report.html.erb): the
# in-browser preview and the source WeasyPrint turns into the PDF. A submitted
# or approved version renders its frozen content; a draft renders the run as it
# is now, under a DRAFT mark.
module CaseReportRenderer
  module_function

  def html(version, content: nil)
    content ||= version.content.presence || CaseReportContent.build(version)
    ApplicationController.render(template: "case_reports/report", layout: false,
                                 assigns: { content: content, sign_off: sign_off(version) })
  end

  def sign_off(version)
    emails = User.where(id: [ version.drafted_by_user_id, version.approved_by_user_id ].compact)
                 .pluck(:id, :email).to_h { |id, email| [ id.to_s, email ] }
    {
      "status" => version.status, "drafted_by" => emails[version.drafted_by_user_id.to_s],
      "submitted_at" => version.submitted_at&.utc&.iso8601,
      "approved_by" => emails[version.approved_by_user_id.to_s], "approved_at" => version.approved_at&.utc&.iso8601,
      "content_sha256" => version.content_sha256
    }.compact
  end
end
