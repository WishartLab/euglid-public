require "rails_helper"

# "Delete now": the files go and the submission closes while the submitter waits;
# the rows follow in SubmissionDeletionJob.
RSpec.describe "Deleting a submission", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:owner_token) { SecureRandom.urlsafe_base64(32) }
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, completed_at: 1.hour.ago,
                claim_digest: Digest::SHA256.hexdigest(owner_token), genome_filename: "SMITH_family.vcf.gz",
                phenotype_terms: [ "HP:0001250" ], pedigree_roles: { "S1" => "proband" })
  end
  let(:dir) { Pathname.new(@uploads).join(job.job_id) }

  around do |example|
    Dir.mktmpdir("uploads") { |root| (@uploads = root) && example.run }
  end

  before do
    allow(ENV).to receive(:[]).and_call_original
    allow(ENV).to receive(:[]).with("UPLOADS_DIR").and_return(@uploads)
    allow(SubmissionDeletionJob).to receive(:perform_async)
    FileUtils.mkdir_p(dir)
    File.write(dir.join("variants.vcf.gz"), "x")
    job.update!(genome_file_path: dir.join("variants.vcf.gz").to_s)
  end

  it "removes the files at once, closes every way in, and queues the rest" do
    claim_as!(owner_token)
    post "/jobs/#{job.job_id}/share"

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:no_content)
    expect(dir).not_to exist
    expect(SubmissionDeletionJob).to have_received(:perform_async).with(job.job_id)
    expect(JobShare.where(job_id: job.id)).to be_empty
    expect(job.reload).to have_attributes(status: "cancelled", claim_digest: nil, genome_filename: nil,
                                          phenotype_terms: [], pedigree_roles: {})
    expect(job.attributes.to_s).not_to include("SMITH")

    get "/api/jobs/#{job.job_id}"
    expect(response).to have_http_status(:not_found)
    get "/api/jobs/mine"
    expect(response.parsed_body["total"]).to eq(0)
  end

  it "works for a failed submission, and for one opened through its private link" do
    job.update!(status: :failed)
    post "/open/access", params: { token: JobPrivateLink.token(job) }, as: :json

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:no_content)
    expect(dir).not_to exist
  end

  it "refuses anybody else, a recipient of the share link included" do
    delete "/jobs/#{job.job_id}"
    expect(response).to have_http_status(:forbidden)

    _share, token = JobShare.issue!(job)
    post "/share/access", params: { token: token }, as: :json
    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:forbidden)
    expect(dir.join("variants.vcf.gz")).to exist
    expect(job.reload).to be_completed
  end

  it "leaves a running submission alone" do
    job.update!(status: :running, completed_at: nil)
    claim_as!(owner_token)

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:conflict)
    expect(dir.join("variants.vcf.gz")).to exist
  end

  # Every unchanged sample submission opens the stored run, and the database
  # removes those submissions with it (jobs.replay_of_id).
  it "never deletes a stored sample run, even for an administrator, but does delete a submission that opened one" do
    job.update!(input_sample: "human_vcf", sample_stored: true)
    replay = Job.create!(job_type: :vcf_file, status: :completed, completed_at: 1.hour.ago, replay_of: job,
                         input_sample: "human_vcf", claim_digest: Digest::SHA256.hexdigest(owner_token))
    claim_as!(owner_token)

    delete "/jobs/#{replay.job_id}"
    expect(response).to have_http_status(:no_content)
    SubmissionDeletion.finish!(replay.reload)
    expect(Job.where(id: [ job.id, replay.id ])).to contain_exactly(job)

    sign_in User.create!(email: "admin@example.test", password: "correct-horse-battery-staple", admin: true)
    delete "/jobs/#{job.job_id}"
    expect(response).to have_http_status(:forbidden)
    expect(response.parsed_body["error"]).to include("stored sample runs")
    expect(job.reload).to be_completed
    expect(dir.join("variants.vcf.gz")).to exist
  end

  it "forgets the accession a FASTA submission named" do
    job.update!(job_type: :file, genome_accession: "GCF_000146045.2")
    claim_as!(owner_token)

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:no_content)
    expect(job.reload.genome_accession).to be_nil
  end

  it "never deletes a public example, even for an administrator" do
    allow(ExampleResult).to receive(:public_job?).and_return(true)
    sign_in User.create!(email: "admin@example.test", password: "correct-horse-battery-staple", admin: true)

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:forbidden)
    expect(response.parsed_body["error"]).to include("public examples")
    expect(dir.join("variants.vcf.gz")).to exist
  end

  it "says so, and changes nothing, when the files cannot be removed" do
    allow(JobArtifacts).to receive(:remove!).and_return(false)
    claim_as!(owner_token)

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:internal_server_error)
    expect(response.parsed_body["error"]).to include("nothing was changed")
    expect(job.reload).to have_attributes(status: "completed", genome_filename: "SMITH_family.vcf.gz")
    expect(SubmissionDeletionJob).not_to have_received(:perform_async)
  end

  it "is still a deletion when the queue cannot be reached" do
    allow(SubmissionDeletionJob).to receive(:perform_async).and_raise(RedisClient::CannotConnectError)
    claim_as!(owner_token)

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:no_content)
    expect(dir).not_to exist
    expect(job.reload).to have_attributes(claim_digest: nil, genome_filename: nil)
  end

  it "is CSRF-protected" do
    previous = ActionController::Base.allow_forgery_protection
    ActionController::Base.allow_forgery_protection = true
    claim_as!(owner_token)

    delete "/jobs/#{job.job_id}"

    expect(response).to have_http_status(:unprocessable_content)
    expect(dir.join("variants.vcf.gz")).to exist
  ensure
    ActionController::Base.allow_forgery_protection = previous
  end
end
