require "rails_helper"

RSpec.describe "Api::Jobs cancel", type: :request do
  # Cancel shares the read predicate, so ownership here is the same
  # per-browser claim token a submitter gets — not the IP fingerprint it replaced.
  let(:owner_token) { SecureRandom.urlsafe_base64(32) }
  let(:owner_claim) { Digest::SHA256.hexdigest(owner_token) }

  # A browser submission still being matched.
  let(:job) do
    Job.create!(job_type: :file, status: :running,
                precheck_state: Job::PRECHECK_SCANNING,
                genome_file_path: "/data/uploads/job_x/genome.fasta",
                claim_digest: owner_claim)
  end

  before do
    allow(ReferenceComparisonJob).to receive(:perform_async)
    claim_as!(owner_token)
  end

  describe "POST /api/jobs/:id/cancel" do
    around do |example|
      Dir.mktmpdir do |tmp|
        @upload_dir = File.join(tmp, "uploads", job.job_id)
        FileUtils.mkdir_p(@upload_dir)
        File.write(File.join(@upload_dir, "genome.fasta"), ">c1\nACGT\n")
        job.update!(genome_file_path: File.join(@upload_dir, "genome.fasta"))
        example.run
      end
    end

    it "cancels the job and deletes the upload from disk" do
      post "/api/jobs/#{job.job_id}/cancel"

      expect(response).to have_http_status(:ok)
      job.reload
      expect(job.status).to eq("cancelled")
      expect(job.precheck_state).to eq(Job::PRECHECK_DECLINED)
      expect(Dir.exist?(@upload_dir)).to be(false)
    end

    it "stops a comparison on the pipeline host before its files are removed" do
      job.update!(precheck_state: Job::PRECHECK_AUTO_SELECTED, comparison_status: "running",
                  result_accession: "GCF_000146045.2")
      expect(ReferenceComparisonCancelJob).to receive(:perform_async).with(job.job_id)

      post "/api/jobs/#{job.job_id}/cancel"

      expect(response).to have_http_status(:ok)
      expect(job.reload.status).to eq("cancelled")
      expect(SubmissionQueue.ahead(job)).to be_nil
      expect(Dir.exist?(@upload_dir)).to be(true)
    end

    it "409s for a job that has already finished" do
      job.update!(status: :completed, completed_at: Time.current)

      post "/api/jobs/#{job.job_id}/cancel"

      expect(response).to have_http_status(:conflict)
      expect(Dir.exist?(@upload_dir)).to be(true)
    end

    it "refuses a job submitted from a different address" do
      job.update!(claim_digest: Digest::SHA256.hexdigest("a different browser"))

      post "/api/jobs/#{job.job_id}/cancel"

      expect(response).to have_http_status(:forbidden)
      expect(Dir.exist?(@upload_dir)).to be(true)
    end
  end
end
