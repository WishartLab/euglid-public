require "digest"

# Renders an approved case report version to PDF: the report's HTML is written
# beside the job's other files and WeasyPrint, on the pipeline host, turns it
# into the PDF (bioservice/tools/report_pdf.py). Rendered once, at approval; the
# file and its SHA-256 are what a reader downloads from then on.
class CaseReportPdf
  class Failed < StandardError; end

  def initialize(version)
    @version = version
    @run = version.case_report.analysis_run
  end

  def render!
    raise Failed, "only an approved version is rendered" unless @version.approved?

    base = "report-#{@version.case_report_id}-v#{@version.number}"
    html_path = File.join(directory, "#{base}.html")
    pdf_path = File.join(directory, "#{base}.pdf")
    File.write(html_path, CaseReportRenderer.html(@version))
    answer = BioServiceClient.render_pdf(html_path: html_path, pdf_path: pdf_path)
    raise Failed, answer["error"].presence || "the PDF was not rendered" unless answer["success"] && File.file?(pdf_path)

    @version.update!(pdf_path: pdf_path, pdf_sha256: Digest::SHA256.file(pdf_path).hexdigest, pdf_error: nil)
  rescue Failed, BioServiceClient::Unavailable, SystemCallError => e
    @version.update!(pdf_error: e.message.to_s.first(500))
    raise
  end

  private

  def directory
    base = JobArtifacts.upload_dir(@run.job)
    raise Failed, "run #{@run.id}'s job has no upload directory to write the report in" if base.blank?

    File.join(base, "reports").tap { |dir| FileUtils.mkdir_p(dir) }
  end
end
