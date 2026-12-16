require "rails_helper"
require "tmpdir"

# An approved version's PDF: the HTML written beside the job's files, WeasyPrint
# on the pipeline host, and the file's checksum recorded.
RSpec.describe CaseReportPdf do
  around do |example|
    Dir.mktmpdir do |root|
      @root = root
      example.run
    end
  end

  let(:reviewer) { User.create!(email: "approver@example.test", password: "correct-horse-battery-staple", reviewer: true) }
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed).tap do |created|
      upload = File.join(@root, "uploads", created.job_id)
      FileUtils.mkdir_p(upload)
      created.update!(genome_file_path: File.join(upload, "trio.vcf.gz"))
    end
  end
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON)
  end
  let(:version) do
    report = run.create_case_report!(created_by_user_id: "1")
    report.versions.create!(number: 1, stage: "final", status: "approved", drafted_by_user_id: "1",
                            approved_by_user_id: reviewer.id.to_s, approved_at: Time.current,
                            content: { "research_use" => CaseReportContent::RESEARCH_USE,
                                       "report" => { "version" => 1, "stage" => "final", "conclusion" => "No finding explains it." },
                                       "run" => { "id" => run.id, "samples" => [] }, "findings" => [] })
  end

  it "writes the HTML, asks the pipeline host for the PDF and records its checksum" do
    expect(BioServiceClient).to receive(:render_pdf) do |html_path:, pdf_path:|
      expect(File.read(html_path)).to include("Research variant report", "No finding explains it.", "approver@example.test")
      expect(File.read(html_path)).not_to include("DRAFT")
      File.write(pdf_path, "%PDF-1.7 rendered")
      { "success" => true, "pdf_path" => pdf_path }
    end

    described_class.new(version).render!

    expect(version.reload.pdf_path).to eq(File.join(@root, "uploads", job.job_id, "reports", "report-#{version.case_report_id}-v1.pdf"))
    expect(version.pdf_sha256).to eq(Digest::SHA256.hexdigest("%PDF-1.7 rendered"))
    expect(version.pdf_error).to be_nil
  end

  it "records why it failed, so the reader is told rather than left waiting" do
    allow(BioServiceClient).to receive(:render_pdf).and_return("success" => false, "error" => "WeasyPrint is not installed on this host")

    expect { described_class.new(version).render! }.to raise_error(described_class::Failed)
    expect(version.reload.pdf_error).to include("WeasyPrint is not installed")
  end

  it "renders a draft under a DRAFT mark from the run as it is now" do
    draft = version.case_report.versions.create!(number: 2, stage: "final", drafted_by_user_id: "1", amendment_reason: "Adds a finding.",
                                                 conclusion: "Draft conclusion.")
    html = CaseReportRenderer.html(draft)

    expect(html).to include("DRAFT", "Draft conclusion.", "Amended.", "Adds a finding.", CaseReportContent::NOT_LOOKED_FOR)
  end
end
