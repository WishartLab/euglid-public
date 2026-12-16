require "rails_helper"

# Accepting what the patient has (F9/E3), from the picker to the run.
#
# The failure this guards against is not a crash. It is a submitter typing five
# HPO terms, one of them wrong, and the pipeline quietly scoring the run against
# four — leaving PP4 and ClinGen section 5 to report a considered negative on
# evidence that never arrived.
RSpec.describe "Patient phenotype", type: :request do
  let!(:seizure) do
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0001250", name: "Seizure", payload: {})
  end
  let!(:spasms) do
    ReferenceTerm.create!(ontology: "HP", term_id: "HP:0011097", name: "Epileptic spasms",
                          synonyms: [ "Infantile spasms" ],
                          definition: "A type of seizure.", payload: {})
  end

  def body = JSON.parse(response.body)

  describe "GET /api/hpo/search" do
    it "matches on the term name" do
      get "/api/hpo/search", params: { q: "seiz" }

      expect(body["terms"].map { |t| t["term_id"] }).to include("HP:0001250")
    end

    # HPO's preferred label for what a clinician says as "infantile spasms" is
    # "Epileptic spasms". A name-only search would tell them the term does not
    # exist, which is the one answer that is certainly wrong.
    it "matches on a synonym the clinician is more likely to type" do
      get "/api/hpo/search", params: { q: "infantile spasms" }

      expect(body["terms"].map { |t| t["term_id"] }).to eq([ "HP:0011097" ])
    end

    it "matches on the id itself" do
      get "/api/hpo/search", params: { q: "HP:0011" }

      expect(body["terms"].map { |t| t["term_id"] }).to eq([ "HP:0011097" ])
    end

    it "says nothing for a query too short to mean anything" do
      get "/api/hpo/search", params: { q: "s" }

      expect(body["terms"]).to be_empty
    end

    # "No ontology is loaded on this server" is an operator's problem the
    # submitter cannot solve by typing more carefully, and an empty result list
    # would tell them to keep trying.
    it "distinguishes an unloaded ontology from a query that matched nothing" do
      ReferenceTerm.where(ontology: "HP").delete_all
      get "/api/hpo/search", params: { q: "seizure" }

      expect(body["terms"]).to be_empty
      expect(body["unavailable"]).to include("No HPO ontology is loaded")
    end
  end

  describe "submitting terms with a file" do
    def upload
      gzip_upload(Rails.root.join("spec/fixtures/variants/hg002_slice.vcf"), original_filename: "sample.vcf.gz")
    end

    def submit(terms)
      allow(VariantIngestJob).to receive(:perform_async)
      post "/api/jobs/file", params: { selected_file: upload, phenotype_terms: terms, data_use_confirmed: true }
    end

    after { Job.find_each { |j| FileUtils.rm_rf(Rails.root.join("data", "uploads", j.job_id)) } }

    it "records them on the job" do
      submit("HP:0001250,HP:0011097")

      expect(response).to have_http_status(:created)
      expect(Job.last.phenotype_terms).to eq(%w[HP:0001250 HP:0011097])
    end

    it "refuses a term the loaded ontology does not have" do
      submit("HP:0001250,HP:9999999")

      expect(response).to have_http_status(:bad_request)
      expect(body["error"]).to include("HP:9999999")
      expect(Job.count).to eq(0)
    end

    it "refuses something that is not an HPO id at all" do
      submit("seizures")

      expect(response).to have_http_status(:bad_request)
      expect(body["error"]).to include("Not HPO term ids")
    end

    it "accepts a submission with no phenotype at all" do
      submit("")

      expect(response).to have_http_status(:created)
      expect(Job.last.phenotype_terms).to eq([])
    end
  end

  describe "carrying them onto the run" do
    let(:job) do
      Job.create!(job_type: :vcf_file, status: :running,
                  genome_file_path: Rails.root.join("spec/fixtures/variants/hg002_slice.vcf").to_s,
                  phenotype_terms: %w[HP:0001250])
    end

    it "copies the terms and marks the proband affected" do
      run = VcfTableIngester.new(job).ingest!

      expect(run.phenotype_terms).to eq(%w[HP:0001250])
      # `samples.affected` has existed unwritten since the schema was designed.
      # Submitting a phenotype *is* the statement that the proband is affected.
      expect(run.samples.find_by(pedigree_role: Sample::PROBAND).affected).to be(true)
    end

    # Unknown, not unaffected. An untested parent of an affected child is exactly
    # the person whose status must not be assumed, and a de novo call resting on
    # an assumed-unaffected parent is the error that matters here.
    it "leaves everyone else's affected status unknown" do
      job.update!(genome_file_path: Rails.root.join("spec/fixtures/variants/giab_trio_designed.vcf").to_s)
      run = VcfTableIngester.new(job).ingest!

      expect(run.samples.where.not(pedigree_role: Sample::PROBAND).pluck(:affected)).to all(be_nil)
    end

    it "records nothing when the submitter gave nothing" do
      job.update!(phenotype_terms: [])
      run = VcfTableIngester.new(job).ingest!

      expect(run.phenotype_terms).to eq([])
      expect(run.samples.first.affected).to be_nil
    end
  end
end
