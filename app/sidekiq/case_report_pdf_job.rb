# Renders an approved case report version to PDF in the background (CaseReportPdf).
class CaseReportPdfJob
  include Sidekiq::Job
  sidekiq_options queue: :low, retry: 2

  def perform(version_id)
    version = CaseReportVersion.find_by(id: version_id)
    return unless version&.approved?
    return if version.pdf_path.present? && File.file?(version.pdf_path)

    CaseReportPdf.new(version).render!
  end
end
