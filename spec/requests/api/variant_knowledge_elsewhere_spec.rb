require "rails_helper"

# What other runs know about a variant: the same allele's assessments in the
# viewer's other runs, and the run's ClinVar reclassifications.
RSpec.describe "Api variant knowledge from other runs", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:owner) { User.create!(email: "owner@example.test", password: "correct-horse-battery-staple", reviewer: true) }
  let(:colleague) { User.create!(email: "colleague@example.test", password: "correct-horse-battery-staple", reviewer: true) }
  let(:admin) { User.create!(email: "admin@example.test", password: "correct-horse-battery-staple", admin: true, reviewer: true) }

  def run_for(user)
    job = Job.create!(job_type: :vcf_file, status: :completed, user_id: user&.id)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON)
  end

  let(:allele) do
    hash = Allele.canonical_hash(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                                 chromosome_accession: "NC_000020.11", pos: 63_413_555, ref: "C", alt: "T")
    Allele.create!(assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION, chromosome_accession: "NC_000020.11",
                   chrom_label: "chr20", pos: 63_413_555, end_pos: 63_413_555, ref: "C", alt: "T",
                   allele_hash: hash, variant_class: Allele::SNV)
  end
  let(:current) { run_for(owner) }
  let(:earlier) { run_for(owner) }
  let(:theirs) { run_for(colleague) }

  def call_on(run, author, classification)
    RunVariant.find_or_create_by!(analysis_run: run, allele: allele) { |rv| rv.filter_status = "PASS" }
    VariantAssessment.create!(allele: allele, analysis_run: run, classification: classification, criteria: %w[PS2],
                              rationale: "de novo", author_user_id: author.id.to_s, asserted_at: Time.current)
  end

  before do
    RunVariant.create!(analysis_run: current, allele: allele, filter_status: "PASS")
    call_on(earlier, owner, "likely_pathogenic")
    call_on(theirs, colleague, "benign")
  end

  def elsewhere(run = current) = get("/api/analysis_runs/#{run.id}/assessments/elsewhere", params: { allele_id: allele.id })
  def body = JSON.parse(response.body)

  it "shows the owner their own other runs' calls, and not a colleague's" do
    sign_in owner
    elsewhere

    expect(response).to have_http_status(:ok)
    expect(body["assessments"].map { |a| [ a["classification"], a.dig("run", "id") ] }).to eq([ [ "likely_pathogenic", earlier.id ] ])
    expect(body["assessments"].first).to include("rationale" => "de novo", "author" => "owner@example.test")
    expect(body["assessments"].first.dig("run", "job_id")).to eq(earlier.job.job_id)
  end

  it "shows an admin every run's call but this one's" do
    call_on(current, owner, "vus")
    sign_in admin
    elsewhere

    expect(body["assessments"].map { |a| a.dig("run", "id") }).to contain_exactly(earlier.id, theirs.id)
  end

  # A share link or claim cookie opens one job; it must not open the lab's others.
  it "shows a reader who is not signed in nothing, and says why" do
    shared = run_for(nil)
    digest = claim_as!
    shared.job.update!(claim_digest: digest)
    RunVariant.create!(analysis_run: shared, allele: allele, filter_status: "PASS")
    elsewhere(shared)

    expect(response).to have_http_status(:ok)
    expect(body["assessments"]).to eq([])
    expect(body["reason"]).to include("Sign in")
  end

  it "refuses a stranger to the run, and an allele the run does not carry" do
    sign_in colleague
    elsewhere
    expect(response).to have_http_status(:not_found)

    sign_in owner
    get "/api/analysis_runs/#{current.id}/assessments/elsewhere", params: { allele_id: 0 }
    expect(response).to have_http_status(:not_found)
  end

  it "answers the run's ClinVar changes to a reader of the run only" do
    get "/api/analysis_runs/#{current.id}/clinvar_changes"
    expect(response).to have_http_status(:not_found)

    sign_in owner
    get "/api/analysis_runs/#{current.id}/clinvar_changes"
    expect(response).to have_http_status(:ok)
    expect(body).to include("status" => "not_annotated")
  end
end
