require "rails_helper"

# The report's workflow rules, held by the model so no caller can go round them.
RSpec.describe CaseReportVersion do
  let(:drafter) { User.create!(email: "drafter@example.test", password: "correct-horse-battery-staple", reviewer: true) }
  let(:approver) { User.create!(email: "approver@example.test", password: "correct-horse-battery-staple", reviewer: true) }
  let(:run) do
    job = Job.create!(job_type: :vcf_file, status: :completed, user_id: drafter.id)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let(:report) { CaseReport.create!(analysis_run: run, created_by_user_id: drafter.id.to_s) }
  let(:version) do
    report.versions.create!(number: 1, stage: "preliminary", drafted_by_user_id: drafter.id.to_s,
                            conclusion: "KCNQ2 de novo explains the epileptic encephalopathy.")
  end

  it "lets only the drafter edit, and only before submission" do
    expect { version.edit!(approver, conclusion: "x") }.to raise_error(described_class::NotAllowed, /drafted this version/)
    version.edit!(drafter, conclusion: "Revised.")
    expect(version.reload.conclusion).to eq("Revised.")

    version.submit!(drafter, { "report" => { "conclusion" => "Revised." } })
    expect { version.edit!(drafter, conclusion: "y") }.to raise_error(described_class::NotAllowed, /no longer be changed/)
  end

  it "freezes the content at submission, with its checksum" do
    version.submit!(drafter, { "findings" => [ { "gene" => "KCNQ2" } ] })

    expect(version).to be_submitted
    expect(version.content).to eq("findings" => [ { "gene" => "KCNQ2" } ])
    expect(version.content_sha256).to eq(Digest::SHA256.hexdigest(version.content.to_json))
    expect(version.submitted_at).to be_present
  end

  it "is approved or returned by a reviewer other than the drafter" do
    version.submit!(drafter, {})
    expect { version.approve!(drafter) }.to raise_error(described_class::NotAllowed, /other than the one who drafted/)
    expect { version.return!(approver, " ") }.to raise_error(described_class::NotAllowed, /what needs changing/)

    version.return!(approver, "Add the segregation result.")
    expect(version.reload).to have_attributes(status: "returned", return_comment: "Add the segregation result.")
    version.edit!(drafter, conclusion: "With segregation.")
    version.submit!(drafter, {})
    version.approve!(approver)
    expect(version.reload).to have_attributes(status: "approved", approved_by_user_id: approver.id.to_s)
    expect { version.approve!(approver) }.to raise_error(described_class::NotAllowed, /Only a submitted version/)
  end

  it "needs something to report before submission" do
    version.update!(conclusion: nil)
    expect { version.submit!(drafter, {}) }.to raise_error(described_class::NotAllowed, /at least one finding or a conclusion/)
  end

  it "makes a later version say why, and refuses a preliminary one after an approved final" do
    version.update!(stage: "final")
    version.submit!(drafter, {})
    version.approve!(approver)

    without_reason = report.versions.build(number: 2, stage: "final", drafted_by_user_id: drafter.id.to_s)
    expect(without_reason).not_to be_valid
    expect(without_reason.errors[:amendment_reason]).to be_present

    preliminary = report.versions.build(number: 2, stage: "preliminary", drafted_by_user_id: drafter.id.to_s,
                                        amendment_reason: "Corrects the HGVS.")
    expect(preliminary).not_to be_valid
    expect(preliminary.errors[:stage].join).to include("after an approved final")
  end
end
