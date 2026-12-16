require "rails_helper"

# The confirm half of "suggest + human confirms" (F7).
#
# Until this endpoint existed, `variant_assessments` was a table with a model, an
# immutable supersedes chain, and no way to put a row in it — the project's
# stated stance was that a human's call is the only authoritative classification,
# and there was nowhere for a human to make one.
#
# What is guarded here is mostly not the happy path. It is that the role gate
# holds, that a classification cannot silently disagree with its own evidence,
# and that a reviewer working from a stale view cannot bury a colleague's call.
RSpec.describe "Api::VariantAssessments", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:reviewer) do
    User.create!(email: "reviewer@example.test", password: "correct-horse-battery-staple",
                 reviewer: true)
  end
  let(:plain_user) do
    User.create!(email: "submitter@example.test", password: "correct-horse-battery-staple")
  end
  let(:owner) { reviewer }
  let(:job) { Job.create!(job_type: :vcf_file, status: :completed, user_id: owner.id) }
  let(:run) do
    AnalysisRun.create!(
      job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      annotation_provider: AnalysisRun::PROVIDER_NATIVE,
      study_design: AnalysisRun::SINGLETON, joint_called: false,
      records_in: 1, records_loaded: 1, records_rejected: 0
    )
  end

  def plant(pos: 100)
    hash = Allele.canonical_hash(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", pos: pos, ref: "A", alt: "G")
    allele = Allele.create!(assembly_accession: run.assembly_accession,
      chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: pos, end_pos: pos,
      ref: "A", alt: "G", allele_hash: hash, variant_class: Allele::SNV)
    RunVariant.create!(analysis_run: run, allele: allele, filter_status: "PASS",
                       first_pass_ordinal: 1, first_pass_template: "rare_disease")
    allele
  end

  let!(:allele) { plant }
  def body = JSON.parse(response.body)
  def post_assessment(**payload)
    post "/api/analysis_runs/#{run.id}/assessments",
         params: { allele_id: allele.id }.merge(payload).to_json,
         headers: { "CONTENT_TYPE" => "application/json" }
  end

  describe "who may record one" do
    # Two different refusals, and the order they arrive in is the point. The read
    # guard runs first, so a stranger never learns the run exists; only a caller
    # who could already read it is told that what they lack is an account.
    it "refuses a stranger without revealing that the run exists" do
      post_assessment(criteria: %w[PM2])

      expect(response).to have_http_status(:not_found)
      expect(VariantAssessment.count).to eq(0)
    end

    it "refuses an anonymous submitter who can read their own run" do
      digest = claim_as!
      job.update!(user_id: nil, claim_digest: digest)
      post_assessment(criteria: %w[PM2])

      expect(response).to have_http_status(:unauthorized)
      expect(VariantAssessment.count).to eq(0)
    end

    # A 403 rather than the 404 admin tooling answers with. The run has already
    # passed the read guard by this point, so there is nothing left to conceal —
    # and an owner who is simply not a reviewer needs to be told which of the two
    # they are missing.
    it "refuses a signed-in user without the reviewer grant" do
      job.update!(user_id: plain_user.id)
      sign_in plain_user
      post_assessment(criteria: %w[PM2])

      expect(response).to have_http_status(:forbidden)
      expect(body["error"]).to include("reviewer role")
    end

    # The reviewer grant is an additional gate, never a bypass of the read guard.
    # Someone qualified to classify variants is not thereby entitled to every
    # submitter's data.
    it "refuses a reviewer who cannot read the run" do
      job.update!(user_id: plain_user.id)
      sign_in reviewer
      post_assessment(criteria: %w[PM2])

      expect(response).to have_http_status(:not_found)
    end

    it "admits an admin, because admin implies reviewer" do
      admin = User.create!(email: "admin@example.test",
                           password: "correct-horse-battery-staple", admin: true)
      sign_in admin
      post_assessment(criteria: %w[PM2])

      expect(response).to have_http_status(:created)
    end
  end

  describe "recording one" do
    before { sign_in reviewer }

    it "defaults the classification to what the criteria combine to" do
      post_assessment(criteria: %w[PVS1 PM2_Supporting], rationale: "de novo stopgain in a constrained gene")

      expect(response).to have_http_status(:created)
      expect(body["assessment"]).to include(
        "classification" => "likely_pathogenic",
        "combined_classification" => "likely_pathogenic",
        "overrides_combination" => false,
        "criteria" => %w[PVS1 PM2_Supporting]
      )
      expect(VariantAssessment.last.author_user_id).to eq(reviewer.id)
    end

    it "records the reviewer's own codes, not the suggester's" do
      post_assessment(criteria: [ "PM2_Supporting" ])

      expect(VariantAssessment.last.criteria).to eq([ "PM2_Supporting" ])
      # PM2 at supporting is not enough for anything, which is the point of
      # letting a curator write the strength down.
      expect(body["assessment"]["classification"]).to eq("vus")
    end

    # ACMG expects a curator to depart from the arithmetic. What it does not expect is a
    # classification that disagrees with its own evidence and says nothing about
    # why, which is the most misleading row this table could hold.
    it "refuses a departure from the points scale with no rationale" do
      post_assessment(criteria: %w[PVS1 PM2_Supporting], classification: "pathogenic")

      expect(response).to have_http_status(:unprocessable_content)
      expect(body["error"]).to include("departs from the likely_pathogenic")
      expect(VariantAssessment.count).to eq(0)
    end

    it "allows the departure once it is explained, and marks it" do
      post_assessment(criteria: %w[PVS1 PM2_Supporting], classification: "pathogenic",
                      rationale: "segregates in four affected relatives (PP1_Strong, not yet coded)")

      expect(response).to have_http_status(:created)
      expect(body["assessment"]["overrides_combination"]).to be(true)
    end

    it "refuses a criterion string that is not an ACMG code" do
      post_assessment(criteria: %w[PM2 LOOKS_BAD])

      expect(response).to have_http_status(:unprocessable_content)
      expect(body["error"]).to include("LOOKS_BAD")
      expect(VariantAssessment.count).to eq(0)
    end

    # An assessment names a run. One recorded against a variant that run never
    # called would be an assertion about a patient nobody looked at.
    it "refuses an allele this run did not call" do
      other = plant(pos: 999)
      RunVariant.where(allele_id: other.id).delete_all
      post "/api/analysis_runs/#{run.id}/assessments",
           params: { allele_id: other.id, criteria: [ "PM2" ] }.to_json,
           headers: { "CONTENT_TYPE" => "application/json" }

      expect(response).to have_http_status(:not_found)
    end
  end

  describe "replacing one" do
    before { sign_in reviewer }
    let!(:existing) do
      VariantAssessment.create!(allele: allele, analysis_run: run,
        classification: VariantAssessment::VUS, criteria: %w[PM2],
        author_user_id: reviewer.id, asserted_at: 1.day.ago)
    end

    # The whole reason the chain exists. A panel opened an hour ago must not be
    # able to bury a classification its reviewer never saw.
    it "refuses to overwrite a live assessment the caller did not name" do
      post_assessment(criteria: %w[PVS1 PM2])

      expect(response).to have_http_status(:conflict)
      expect(body["error"]).to include("have not seen")
      expect(body.dig("current", "id")).to eq(existing.id)
      expect(VariantAssessment.count).to eq(1)
    end

    it "supersedes the one it names, and leaves it readable" do
      post_assessment(criteria: %w[PVS1 PM2], supersedes_id: existing.id)

      expect(response).to have_http_status(:created)
      expect(VariantAssessment.count).to eq(2)
      expect(VariantAssessment.current_for(allele.id, run.id).map(&:id))
        .to eq([ body.dig("assessment", "id") ])
      expect(existing.reload.classification).to eq(VariantAssessment::VUS)
    end

    it "refuses a predecessor that has already been superseded" do
      VariantAssessment.create!(allele: allele, analysis_run: run,
        classification: VariantAssessment::BENIGN, criteria: %w[BP7],
        author_user_id: reviewer.id, asserted_at: Time.current, supersedes: existing)

      post_assessment(criteria: %w[PVS1], supersedes_id: existing.id)

      expect(response).to have_http_status(:conflict)
    end
  end

  describe "reading them back" do
    let!(:first) do
      VariantAssessment.create!(allele: allele, analysis_run: run,
        classification: VariantAssessment::VUS, criteria: %w[PM2],
        author_user_id: reviewer.id, asserted_at: 2.days.ago)
    end
    let!(:second) do
      VariantAssessment.create!(allele: allele, analysis_run: run,
        classification: VariantAssessment::LIKELY_PATHOGENIC, criteria: %w[PVS1 PM2],
        author_user_id: reviewer.id, asserted_at: 1.day.ago, supersedes: first)
    end

    it "returns only the live one by default" do
      sign_in reviewer
      get "/api/analysis_runs/#{run.id}/assessments"

      expect(body["assessments"].map { |a| a["id"] }).to eq([ second.id ])
    end

    it "returns the history on request" do
      sign_in reviewer
      get "/api/analysis_runs/#{run.id}/assessments", params: { history: "true" }

      expect(body["assessments"].map { |a| a["id"] }).to eq([ first.id, second.id ])
    end

    # A share link is a read-only capability handed to a collaborator. It should
    # not also disclose the account names of a lab's reviewers.
    it "names the author to reviewers and withholds it from everyone else" do
      sign_in reviewer
      get "/api/analysis_runs/#{run.id}/assessments"
      expect(body["assessments"].first["author"]).to eq(reviewer.email)

      job.update!(user_id: plain_user.id)
      sign_in plain_user
      get "/api/analysis_runs/#{run.id}/assessments"
      expect(body["assessments"].first["author"]).to be_nil
      expect(body["assessments"].first["classification"]).to eq("likely_pathogenic")
    end

    it "rides along with the candidate list, live row only" do
      sign_in reviewer
      get "/api/analysis_runs/#{run.id}/variants"

      expect(body["variants"].first["assessment"]).to include(
        "id" => second.id, "classification" => "likely_pathogenic"
      )
    end

    it "reports null for a variant nobody has classified" do
      other = plant(pos: 555)
      sign_in reviewer
      get "/api/analysis_runs/#{run.id}/variants"

      row = body["variants"].find { |v| v["allele_id"] == other.id }
      expect(row).to have_key("assessment")
      expect(row["assessment"]).to be_nil
    end
  end

  describe "the combining preview" do
    before { sign_in reviewer }

    it "answers on the points scale, with the total, and writes nothing" do
      post "/api/analysis_runs/#{run.id}/assessments/preview",
           params: { criteria: %w[PVS1 PM2_Supporting] }.to_json,
           headers: { "CONTENT_TYPE" => "application/json" }

      expect(body.dig("combined", "classification")).to eq("likely_pathogenic")
      expect(body.dig("combined", "points")).to eq(9)
      expect(VariantAssessment.count).to eq(0)
    end
  end

  describe "the run's viewer block" do
    it "tells a reviewer they may assess, and hands them the code vocabulary" do
      sign_in reviewer
      get "/api/analysis_runs/#{run.id}"

      expect(body.dig("viewer", "can_assess")).to be(true)
      expect(body.dig("viewer", "acmg_vocabulary", "PM2", "tokens", "supporting"))
        .to eq("PM2_Supporting")
    end

    it "tells everyone else they may not, and sends them nothing extra" do
      job.update!(user_id: plain_user.id)
      sign_in plain_user
      get "/api/analysis_runs/#{run.id}"

      expect(body["viewer"]).to eq({ "can_assess" => false })
    end
  end
end
