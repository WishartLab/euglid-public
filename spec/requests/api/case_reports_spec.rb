require "rails_helper"

# A run's research report, end to end: one reviewer drafts and submits, another
# approves, the PDF is rendered, and a share-link reader sees only what is
# approved.
RSpec.describe "Api::CaseReports", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:drafter) { User.create!(email: "drafter@example.test", password: "correct-horse-battery-staple", reviewer: true) }
  # The approver must be able to open the run: an admin, as here, or a reviewer
  # the drafter sent a share link to (JobAuthorization), as for assessments.
  let(:approver) { User.create!(email: "approver@example.test", password: "correct-horse-battery-staple", reviewer: true, admin: true) }
  let(:outsider) { User.create!(email: "outsider@example.test", password: "correct-horse-battery-staple", reviewer: true) }
  let(:submitter) { User.create!(email: "submitter@example.test", password: "correct-horse-battery-staple") }
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, user_id: drafter.id) }
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO,
                        phenotype_terms: %w[HP:0001250])
  end

  def plant(pos, gene, classification)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                                 pos: pos, ref: "C", alt: "T")
    allele = Allele.create!(assembly_accession: run.assembly_accession, chromosome_accession: "NC_000020.11",
                            chrom_label: "chr20", pos: pos, end_pos: pos, ref: "C", alt: "T", allele_hash: hash,
                            variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS", inheritance: "de_novo",
                       first_pass_ordinal: 1, first_pass_template: "rare_disease")
    AlleleAnnotation.create!(allele: allele, analysis_run: run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                             match_method: AlleleAnnotation::MATCH_EXACT_NORMALIZED,
                             payload: { "gene_symbol" => gene, "vep_hgvsc" => "NM_172107.4:c.1658G>A",
                                        "acmg_classification" => "likely_pathogenic", "acmg_criteria" => %w[PS2 PM2],
                                        "acmg_evidence" => { "PS2" => { "strength" => "strong" }, "PM2" => { "strength" => "supporting" } },
                                        "gnomad_exome_all" => nil })
    VariantAssessment.create!(allele: allele, analysis_run: run, classification: classification, criteria: %w[PS2],
                              rationale: "de novo in an affected child", author_user_id: drafter.id.to_s,
                              asserted_at: Time.current)
    allele
  end

  let!(:kcnq2) { plant(63_413_555, "KCNQ2", "likely_pathogenic") }
  let!(:ttn) { plant(63_500_000, "TTN", "vus") }
  let(:base) { "/api/analysis_runs/#{run.id}/report" }

  def body = JSON.parse(response.body)
  def json_post(path, params = {}) = post(path, params: params.to_json, headers: { "CONTENT_TYPE" => "application/json" })
  def json_patch(path, params = {}) = patch(path, params: params.to_json, headers: { "CONTENT_TYPE" => "application/json" })

  it "goes from draft to an approved PDF with two reviewers, and keeps every version" do
    sign_in drafter
    get base
    expect(body).to include("report" => nil, "can_start" => true)
    expect(body["selectable"].map { |v| v["gene"] }).to contain_exactly("KCNQ2", "TTN")

    json_post "#{base}/versions"
    expect(response).to have_http_status(:created)
    # A first version reports what reviewers called (likely) pathogenic.
    expect(body["version"]).to include("number" => 1, "stage" => "preliminary", "status" => "draft",
                                       "finding_allele_ids" => [ kcnq2.id ], "other_allele_ids" => [ ttn.id ], "can_edit" => true)

    json_patch "#{base}/versions/1", conclusion: "A de novo KCNQ2 variant explains the seizures.", stage: "final"
    expect(body["version"]).to include("stage" => "final")
    json_post "#{base}/versions/1/submit"
    expect(body["version"]).to include("status" => "submitted")
    content = CaseReportVersion.find_by!(number: 1).content
    expect(content["findings"].first).to include("gene" => "KCNQ2")
    expect(content["findings"].first["assessment"]).to include("classification" => "likely_pathogenic", "author" => "drafter@example.test")
    expect(content["findings"].first["cause_summary"].map { |p| p["key"] }).to include("classification", "family")
    expect(content["other_findings"].first).to include("gene" => "TTN")

    # The drafter cannot approve their own report.
    json_post "#{base}/versions/1/approve"
    expect(response).to have_http_status(:unprocessable_entity)

    # A reviewer who cannot open the run cannot see or approve its report.
    sign_in outsider
    json_post "#{base}/versions/1/approve"
    expect(response).to have_http_status(:not_found)

    sign_in approver
    get base
    expect(body.dig("report", "versions", 0)).to include("can_review" => true, "can_edit" => false)
    get "#{base}/versions/1/preview"
    expect(response.media_type).to eq("text/html")
    expect(response.body).to include("Research variant report", "KCNQ2", "AWAITING APPROVAL", "Is this the cause?")

    expect(CaseReportPdfJob).to receive(:perform_async)
    json_post "#{base}/versions/1/approve"
    expect(body["version"]).to include("status" => "approved", "approved_by" => "approver@example.test")

    get "#{base}/versions/1/pdf"
    expect(response).to have_http_status(:conflict)
    expect(body["rendering"]).to be(true)

    # An amendment needs its reason and starts from version 1.
    json_post "#{base}/versions"
    expect(response).to have_http_status(:unprocessable_entity)
    json_post "#{base}/versions", amendment_reason: "Adds the segregation result."
    expect(body["version"]).to include("number" => 2, "stage" => "final", "finding_allele_ids" => [ kcnq2.id ])
    json_post "#{base}/versions", amendment_reason: "again"
    expect(response).to have_http_status(:conflict)
  end

  # A reader without the reviewer role — a share-link collaborator, or here an
  # anonymous submitter holding the claim cookie, who is read the same way.
  it "serves the approved PDF and shows a reader who is not a reviewer only what is approved" do
    report = run.create_case_report!(created_by_user_id: drafter.id.to_s)
    approved = report.versions.create!(number: 1, stage: "final", status: "approved", drafted_by_user_id: drafter.id.to_s,
                                       approved_by_user_id: approver.id.to_s, approved_at: Time.current, content: {})
    report.versions.create!(number: 2, stage: "final", status: "draft", drafted_by_user_id: drafter.id.to_s,
                            amendment_reason: "Working copy.")
    Dir.mktmpdir do |dir|
      approved.update!(pdf_path: File.join(dir, "r.pdf").tap { |path| File.write(path, "%PDF-1.7 test") })

      digest = claim_as!
      job.update!(user_id: nil, claim_digest: digest)
      get base

      expect(body.dig("report", "versions").map { |v| v["number"] }).to eq([ 1 ])
      expect(body).to include("can_start" => false, "selectable" => [])
      get "#{base}/versions/2/preview"
      expect(response).to have_http_status(:not_found)
      get "#{base}/versions/1/pdf"
      expect(response).to have_http_status(:ok)
      expect(response.media_type).to eq("application/pdf")
      expect(response.headers["Content-Disposition"]).to include("euglid-report-run#{run.id}-v1.pdf")
    end
  end

  it "refuses writes to a reader who is not a reviewer, and the run to a stranger" do
    get base
    expect(response).to have_http_status(:not_found)

    job.update!(user_id: submitter.id)
    sign_in submitter
    json_post "#{base}/versions"
    expect(response).to have_http_status(:forbidden)
  end
end
