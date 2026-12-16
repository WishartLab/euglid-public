require "rails_helper"

# Every read over a job's data, held to one rule.
#
# Before this, the whole variant surface was open: anyone who guessed a `job_id`
# — 48 bits — could read a stranger's candidates, their evidence panel, their
# uploaded genome, and their raw VCF export. The rule is admin, or the signed-in
# owner, or a matching per-browser claim token.
#
# The endpoints are enumerated rather than sampled on purpose. This is the kind
# of guard that gets added to nine routes and forgotten on the tenth, and a
# missed route here is a data leak, not a bug.
RSpec.describe "Job read authorization", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:admin) do
    User.create!(email: "read-admin@example.test",
                 password: "correct-horse-battery-staple", admin: true)
  end
  let(:other_user) do
    User.create!(email: "not-the-owner@example.test",
                 password: "correct-horse-battery-staple")
  end

  # The default client holds no claim cookie, so it is a stranger to this job
  # until an example calls `claim!`.
  let(:token) { SecureRandom.urlsafe_base64(32) }
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed,
                claim_digest: Digest::SHA256.hexdigest(token))
  end

  def claim! = claim_as!(token)

  # Every GET that exposes something about a job. Several 404 for their own
  # reasons — no artifact on disk, no analysis run — so the assertion for the
  # owner is about not being turned away, not about a 200.
  def read_paths(job)
    {
      "job status (API)" => "/api/jobs/#{job.job_id}",
      "analysis run for job" => "/api/jobs/#{job.job_id}/analysis_run",
      "comparison results (API)" => "/api/results/#{job.job_id}",
      "legacy variant data" => "/api/variant/#{job.job_id}",
      "legacy manifest" => "/api/uploads/#{job.job_id}/manifest",
      "legacy default subset" => "/api/uploads/#{job.job_id}/variants/default",
      "legacy range" => "/api/uploads/#{job.job_id}/variants/range",
      "legacy details" => "/api/uploads/#{job.job_id}/variants/details",
      "legacy sequence" => "/api/uploads/#{job.job_id}/variants/sequence",
      "legacy density" => "/api/uploads/#{job.job_id}/variants/density",
      "legacy table" => "/api/uploads/#{job.job_id}/variants/table",
      "legacy export" => "/api/uploads/#{job.job_id}/variants/export",
      "legacy genes" => "/api/uploads/#{job.job_id}/variants/genes"
    }
  end

  describe "a browser holding no claim token" do
    it "is refused at every endpoint" do
      read_paths(job).each do |name, path|
        get path
        expect(response).to have_http_status(:not_found), "#{name} leaked to a stranger"
        expect(response.body).not_to include(job.job_id), "#{name} echoed the job id back"
      end
    end

    # A 403 would confirm the job exists at that id, which is the thing worth
    # hiding when the id is short and the surface is enumerable.
    it "answers 404 rather than 403, so a guessed id is not confirmed" do
      get "/api/jobs/#{job.job_id}"
      refused = [ response.status, response.parsed_body ]

      get "/api/jobs/job_ffffffffffff"
      expect([ response.status, response.parsed_body ]).to eq(refused)
    end

    # Reads must never mint a token. Handing a cookie to someone who is only
    # looking would make the next job they see appear to be theirs.
    it "is not given a claim token by asking" do
      get "/api/jobs/#{job.job_id}"

      expect(response.cookies).not_to have_key(JobClaim::COOKIE.to_s)
    end
  end

  describe "the browser that submitted" do
    it "reads its own job" do
      claim!
      get "/api/jobs/#{job.job_id}"

      expect(response).to have_http_status(:ok)
      expect(response.parsed_body["job_id"]).to eq(job.job_id)
    end

    # The reason the claim token replaced the IP fingerprint. A university egress
    # address covers thousands of people; sharing a network must not share a job.
    it "does not extend to another browser on the same network" do
      claim_as!(SecureRandom.urlsafe_base64(32)) # a different token, same client
      get "/api/jobs/#{job.job_id}"

      expect(response).to have_http_status(:not_found)
    end
  end

  # Blank-matches-blank would hand every job created before claim_digest existed
  # to whoever asked first, which is the opposite of the point.
  describe "a job with no owner at all" do
    let(:orphan) { Job.create!(job_type: :vcf_file, status: :completed) }

    it "is readable by nobody but an admin" do
      get "/api/jobs/#{orphan.job_id}"
      expect(response).to have_http_status(:not_found)

      claim!
      get "/api/jobs/#{orphan.job_id}"
      expect(response).to have_http_status(:not_found)

      sign_in admin
      get "/api/jobs/#{orphan.job_id}"
      expect(response).to have_http_status(:ok)
    end
  end

  describe "an explicitly published example result" do
    let(:example_job) { Job.create!(job_type: :vcf_file, status: :completed) }

    before do
      allow(ExampleResult).to receive(:public_job?).and_call_original
      allow(ExampleResult).to receive(:public_job?).with(example_job).and_return(true)
    end

    it "is readable without a claim cookie" do
      get "/api/jobs/#{example_job.job_id}"

      expect(response).to have_http_status(:ok)
    end

    it "is public for reads only, not cancellation" do
      post "/api/jobs/#{example_job.job_id}/cancel"

      expect(response).to have_http_status(:forbidden)
    end
  end

  describe "the signed-in owner" do
    let(:owner) do
      User.create!(email: "owner@example.test", password: "correct-horse-battery-staple")
    end
    let(:owned) do
      Job.create!(job_type: :vcf_file, status: :completed, user_id: owner.id)
    end

    # The whole point of recording user_id: a cookie dies when it is cleared or
    # the researcher moves to another machine, and an account does not.
    it "reads their job from a browser that holds no claim token" do
      sign_in owner
      get "/api/jobs/#{owned.job_id}"

      expect(response).to have_http_status(:ok)
    end

    it "does not let a different signed-in user read it" do
      sign_in other_user
      get "/api/jobs/#{owned.job_id}"

      expect(response).to have_http_status(:not_found)
    end
  end

  describe "what submitting records" do
    def submit!
      post "/api/jobs/file",
           params: { selected_file: gzip_upload(
             Rails.root.join("spec/fixtures/variants/giab_trio_designed.vcf"), original_filename: "giab_trio_designed.vcf.gz"
           ), data_use_confirmed: true }
    end

    it "binds the job to the account when the submitter is signed in" do
      owner = User.create!(email: "submitter@example.test", password: "correct-horse-battery-staple")
      sign_in owner
      submit!

      expect(Job.order(:id).last.user_id).to eq(owner.id)
    end

    it "mints a claim token for an anonymous submitter and stores only its digest" do
      submit!
      created = Job.order(:id).last

      expect(created.user_id).to be_nil
      expect(created.claim_digest).to be_present
      # The token itself is never in the table — a dump of jobs hands over nothing.
      expect(created.claim_digest).not_to eq(response.cookies[JobClaim::COOKIE.to_s])
    end

    it "lets that submitter read the job it just created" do
      submit!
      created = Job.order(:id).last

      get "/api/jobs/#{created.job_id}"
      expect(response).to have_http_status(:ok)
    end

    # Still an IP bucket, and still only that: the throttle needs to count a
    # network, which is exactly what the claim token must not do.
    it "keeps recording the submitter fingerprint for throttling" do
      submit!

      expect(Job.order(:id).last.submitter_key).to be_present
    end
  end

  describe "the canonical read API" do
    let(:run) do
      AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                          annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                          study_design: AnalysisRun::SINGLETON)
    end

    it "hides the run and its candidates from a stranger" do
      [ "/api/analysis_runs/#{run.id}", "/api/analysis_runs/#{run.id}/variants" ].each do |path|
        get path
        expect(response).to have_http_status(:not_found), path
      end
    end

    it "serves both to the owner" do
      claim!
      get "/api/analysis_runs/#{run.id}"
      expect(response).to have_http_status(:ok)

      get "/api/analysis_runs/#{run.id}/variants"
      expect(response).to have_http_status(:ok)
    end

    # Run ids are sequential integers, so "not yours" and "no such run" have to be
    # indistinguishable or the table is walkable.
    it "gives the same answer for someone else's run and a nonexistent one" do
      get "/api/analysis_runs/#{run.id}"
      not_mine = [ response.status, response.parsed_body ]

      get "/api/analysis_runs/#{AnalysisRun.maximum(:id).to_i + 1000}"
      expect([ response.status, response.parsed_body ]).to eq(not_mine)
    end

    it "lets an admin read anyone's run" do
      sign_in admin
      get "/api/analysis_runs/#{run.id}"

      expect(response).to have_http_status(:ok)
    end
  end

  describe "the HTML pages, which are what a browser actually hits" do
    it "redirects a stranger away from the results page and the status page" do
      [ "/variants/#{job.job_id}", "/jobs/#{job.job_id}", "/results/#{job.job_id}" ].each do |path|
        get path
        expect(response).to redirect_to(root_path), path
      end
    end

    # Reaching the view layer *is* the assertion: the guard redirects before
    # rendering, so getting as far as a template proves authorization passed.
    #
    # It has to be written this way because `app/assets/builds/*` is gitignored
    # and neither CI nor this suite builds assets, so no HTML page can be
    # rendered in a spec at all — see the testing limits in docs/VARIANT_PIPELINE.
    # The rescue is narrowed to that one error so any *other* template failure
    # still fails the example.
    it "lets the owner through to the page" do
      claim!
      [ "/variants/#{job.job_id}", "/jobs/#{job.job_id}", "/results/#{job.job_id}" ].each do |path|
        begin
          get path
          expect(response).not_to redirect_to(root_path), path
        rescue ActionView::Template::Error => e
          raise unless e.message.include?("was not found in the load path")
        end
      end
    end
  end

  describe "the state-changing endpoints keep their own answer" do
    # Unchanged behaviour, asserted so the shared predicate refactor cannot
    # quietly turn a 403 into a 404 or vice versa.
    it "answers 403 for a stranger, not 404" do
      post "/api/jobs/#{job.job_id}/cancel"

      expect(response).to have_http_status(:forbidden)
    end
  end

  # error_detail is the raw diagnostic of a failure nobody anticipated — an
  # exception class, a message, sometimes a server path. The owner reads
  # error_message, written for them; the diagnostic is for admins.
  describe "the raw diagnostic" do
    before { job.update!(status: :failed, error_message: "We encountered an error in the pipeline.",
                         error_detail: "NoMethodError: undefined method 'x' for nil (/apps/euglid/secret)") }

    it "never reaches the job's owner" do
      claim!

      get "/api/jobs/#{job.job_id}"
      expect(response.parsed_body).not_to have_key("error_detail")
      expect(response.body).not_to include("NoMethodError")

      get "/api/jobs/mine"
      expect(response.body).not_to include("NoMethodError")
    end

    it "is listed for admins" do
      sign_in admin
      get "/api/jobs"

      listed = response.parsed_body["jobs"].find { |row| row["job_id"] == job.job_id }
      expect(listed["error_detail"]).to start_with("NoMethodError")
    end
  end
end
