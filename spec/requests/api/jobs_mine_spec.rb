require "rails_helper"

# "Where did my submission go?"
#
# The list exists so that leaving the status page is not the same as losing the
# job. Its whole risk is scoping: backed by the wrong key it stops being *your*
# submissions and becomes everyone's.
RSpec.describe "GET /api/jobs/mine", type: :request do
  include Devise::Test::IntegrationHelpers

  def make_job(claim: nil, user: nil, status: :completed, **attrs)
    Job.create!(job_type: :vcf_file, status: status,
                claim_digest: claim, user_id: user&.id, **attrs)
  end

  def listed = response.parsed_body["jobs"].map { |job| job["job_id"] }

  describe "an anonymous browser" do
    it "sees the jobs it submitted and nothing else" do
      digest = claim_as!
      mine = make_job(claim: digest)
      make_job(claim: Digest::SHA256.hexdigest("someone else"))

      get "/api/jobs/mine"

      expect(response).to have_http_status(:ok)
      expect(listed).to eq([ mine.job_id ])
    end

    # The reason this is not backed by submitter_key. Two people at one
    # university share an egress IP; they must not share a submissions list.
    it "does not see a job submitted from the same network by another browser" do
      neighbour = make_job(claim: Digest::SHA256.hexdigest("the person at the next desk"))
      claim_as!

      get "/api/jobs/mine"

      expect(listed).not_to include(neighbour.job_id)
      expect(listed).to be_empty
    end

    it "gets an empty list, and no cookie, when it has never submitted" do
      make_job(claim: Digest::SHA256.hexdigest("not yours"))

      get "/api/jobs/mine"

      expect(response).to have_http_status(:ok)
      expect(response.parsed_body["total"]).to eq(0)
      expect(response.cookies).not_to have_key(JobClaim::COOKIE.to_s)
    end
  end

  describe "a signed-in user" do
    let(:user) { User.create!(email: "lister@example.test", password: "correct-horse-battery-staple") }

    it "sees the jobs bound to the account from any browser" do
      mine = make_job(user: user)

      sign_in user
      get "/api/jobs/mine"

      expect(listed).to eq([ mine.job_id ])
    end

    # Someone who submitted anonymously and signed in afterwards should see both,
    # not have to pick which identity to browse as.
    it "sees account jobs and this browser's anonymous jobs together" do
      digest = claim_as!
      anonymous = make_job(claim: digest)
      account = make_job(user: user)

      sign_in user
      get "/api/jobs/mine"

      expect(listed).to match_array([ anonymous.job_id, account.job_id ])
    end

    it "does not see another user's jobs" do
      other = User.create!(email: "other@example.test", password: "correct-horse-battery-staple")
      theirs = make_job(user: other)

      sign_in user
      get "/api/jobs/mine"

      expect(listed).not_to include(theirs.job_id)
    end

    # "Mine" means mine even for an operator. /admin/jobs is where everything lives.
    it "does not turn into every job just because the user is an admin" do
      admin = User.create!(email: "admin-lister@example.test",
                           password: "correct-horse-battery-staple", admin: true)
      make_job(claim: Digest::SHA256.hexdigest("someone"))

      sign_in admin
      get "/api/jobs/mine"

      expect(response.parsed_body["total"]).to eq(0)
    end
  end

  describe "the payload" do
    it "counts the active ones so the header can show a badge" do
      digest = claim_as!
      make_job(claim: digest, status: :running)
      make_job(claim: digest, status: :pending)
      make_job(claim: digest, status: :completed)

      get "/api/jobs/mine"

      expect(response.parsed_body["total"]).to eq(3)
      expect(response.parsed_body["active"]).to eq(2)
    end

    it "returns newest first" do
      digest = claim_as!
      old = make_job(claim: digest, created_at: 2.days.ago)
      new = make_job(claim: digest, created_at: 1.minute.ago)

      get "/api/jobs/mine"

      expect(listed).to eq([ new.job_id, old.job_id ])
    end

    it "carries what a row needs and not the heavy payloads" do
      digest = claim_as!
      make_job(claim: digest, status: :running, genome_filename: "trio.vcf",
               scan_stats: { "big" => "payload" }, match_candidates: [ { "a" => 1 } ])

      get "/api/jobs/mine"
      row = response.parsed_body["jobs"].first

      expect(row).to include("job_id", "status", "active", "progress", "genome_filename")
      expect(row["active"]).to be(true)
      expect(row.keys).not_to include("scan_stats", "match_candidates")
    end

    it "gives a waiting submission its place in the queue" do
      make_job(claim: Digest::SHA256.hexdigest("someone else"), status: :running, created_at: 1.hour.ago)
      digest = claim_as!
      waiting = make_job(claim: digest, status: :queued)
      finished = make_job(claim: digest, status: :completed, created_at: 2.hours.ago)

      get "/api/jobs/mine"
      rows = response.parsed_body["jobs"].index_by { |job| job["job_id"] }

      expect(rows[waiting.job_id]["queue_ahead"]).to eq(1)
      expect(rows[finished.job_id]["queue_ahead"]).to be_nil
    end

    # Deletion on a timer must be visible before it happens, not a surprise.
    it "says when an anonymous submission will be removed" do
      digest = claim_as!
      make_job(claim: digest, completed_at: 1.day.ago)

      get "/api/jobs/mine"

      expires = Time.zone.parse(response.parsed_body["jobs"].first["expires_at"])
      expect(expires).to be_within(1.minute).of(1.day.ago + JobRetention.anonymous_window)
    end

    it "gives a running job no expiry, because nothing will remove it" do
      digest = claim_as!
      make_job(claim: digest, status: :running, completed_at: nil)

      get "/api/jobs/mine"

      expect(response.parsed_body["jobs"].first["expires_at"]).to be_nil
    end

    it "bounds the list rather than paging into history" do
      digest = claim_as!
      (Api::JobsController::MAX_MINE + 5).times { make_job(claim: digest) }

      get "/api/jobs/mine"

      expect(response.parsed_body["jobs"].size).to eq(Api::JobsController::MAX_MINE)
    end
  end

  describe "DELETE /api/jobs/mine" do
    it "forgets this browser's submissions without touching the jobs" do
      digest = claim_as!
      job = make_job(claim: digest)

      delete "/api/jobs/mine"
      expect(response).to have_http_status(:no_content)

      get "/api/jobs/mine"
      expect(response.parsed_body["total"]).to eq(0)

      # The control says "forget on this browser", and that is all it does.
      expect(Job.exists?(job.id)).to be(true)
    end
  end
end
