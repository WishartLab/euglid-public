require "rails_helper"

RSpec.describe "Job API security guards", type: :request do
  include Devise::Test::IntegrationHelpers

  let(:ip) { "203.0.113.7" }
  let(:submitter_key) { JobSubmitterKey.generate(ip) }
  let(:admin) do
    User.create!(
      email: "security-admin@example.test",
      password: "correct-horse-battery-staple",
      admin: true
    )
  end

  def genome_upload(original_filename: "genome.fasta.gz")
    gzip_upload(Rails.root.join("spec/fixtures/tiny_genome.fasta"), original_filename: original_filename)
  end

  describe "POST /api/jobs/file — DB-backed throttling" do
    it "rejects a new submission once the active-job cap is reached" do
      cap = Api::JobsController::MAX_ACTIVE_JOBS_PER_IP
      cap.times { Job.create!(job_type: :file, status: :queued, submitter_key: submitter_key) }

      post "/api/jobs/file",
           params: { genome_file: genome_upload },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:too_many_requests)
      expect(Job.where(submitter_key: submitter_key).count).to eq(cap)
    end

    it "rejects when the short-term submission rate is exceeded" do
      Api::JobsController::MAX_JOBS_PER_WINDOW.times do
        Job.create!(job_type: :file, status: :completed, submitter_key: submitter_key)
      end

      post "/api/jobs/file",
           params: { genome_file: genome_upload },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:too_many_requests)
    end
  end

  # Reference genomes are built by EUGLID's maintainers, not by visitors.
  describe "POST /api/jobs/reference" do
    it "refuses a visitor without creating a job" do
      post "/api/jobs/reference",
           params: { accession: "GCF_000146045.2" },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:unauthorized)
      expect(Job.count).to eq(0)
    end

    it "hides itself from a signed-in user who is not an admin" do
      sign_in User.create!(email: "visitor@example.test", password: "correct-horse-battery-staple")

      post "/api/jobs/reference",
           params: { accession: "GCF_000146045.2" },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:not_found)
      expect(Job.count).to eq(0)
    end

    it "queues an admin's build" do
      allow(ReferenceGenomeJob).to receive(:perform_async)
      sign_in admin

      post "/api/jobs/reference",
           params: { accession: "GCF_000146045.2" },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:created)
      expect(ReferenceGenomeJob).to have_received(:perform_async).with(Job.last.job_id)
    end
  end

  describe "input and disclosure controls" do
    it "rejects malformed accessions before creating a job" do
      sign_in admin

      post "/api/jobs/reference",
           params: { accession: "GCF_../../tmp/injected" },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:bad_request)
      expect(Job.count).to eq(0)
    end

    it "refuses a .zip that is not an archive before creating a job" do
      upload = Rack::Test::UploadedFile.new(
        StringIO.new("not really a zip"),
        "application/zip",
        original_filename: "variants.zip"
      )

      post "/api/jobs/file", params: { selected_file: upload, data_use_confirmed: true }, headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:unprocessable_content)
      expect(response.parsed_body["error"]).to start_with("variants.zip is not compressed.")
      expect(Job.count).to eq(0)
    end

    it "rejects unsupported RNA-seq evidence before creating a job" do
      allow(FileAnnotationJob).to receive(:perform_async)
      rnaseq = Rack::Test::UploadedFile.new(
        StringIO.new("@read\nACGT\n+\n!!!!\n"),
        "text/plain",
        original_filename: "reads.fastq"
      )

      post "/api/jobs/file",
           params: { genome_file: genome_upload, rnaseq_file: rnaseq },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:bad_request)
      expect(Job.count).to eq(0)
      expect(response.body).to include("RNA-seq and protein evidence are not supported")
    end

    it "does not expose exception details to upload clients" do
      allow(Job).to receive(:create!).and_raise(StandardError, "database-secret-detail")

      post "/api/jobs/file",
           params: { genome_file: genome_upload },
           headers: { "REMOTE_ADDR" => ip }

      expect(response).to have_http_status(:internal_server_error)
      expect(response.body).not_to include("database-secret-detail")
    end

    it "restricts the job collection to administrators" do
      get "/api/jobs"
      expect(response).not_to have_http_status(:ok)

      sign_in admin
      get "/api/jobs", params: { limit: 10_000 }
      expect(response).to have_http_status(:ok)
    end
  end

  describe "POST /admin/jobs/clear_queued" do
    it "does not clear the queue for anonymous callers" do
      Job.create!(job_type: :reference, status: :queued,
                  submitter_key: JobSubmitterKey.generate("1.2.3.4"))

      post "/admin/jobs/clear_queued"

      expect(response).not_to have_http_status(:ok)
      expect(Job.where(status: :queued).count).to eq(1)
    end

    it "rejects a signed-in admin when CSRF protection is enabled and the token is missing" do
      previous = ActionController::Base.allow_forgery_protection
      ActionController::Base.allow_forgery_protection = true
      sign_in admin

      post "/admin/jobs/clear_queued"

      expect(response).to have_http_status(:unprocessable_content)
    ensure
      ActionController::Base.allow_forgery_protection = previous
    end

    it "removes an authorized queued job and its verified upload directory" do
      job = Job.create!(job_type: :file, status: :queued, submitter_key: submitter_key)
      dir = Rails.root.join("data", "uploads", job.job_id)
      FileUtils.mkdir_p(dir)
      path = dir.join("genome.fasta")
      File.binwrite(path, ">test\nACGT\n")
      job.update!(genome_file_path: path.to_s)
      sign_in admin

      post "/admin/jobs/clear_queued"

      expect(response).to have_http_status(:ok)
      expect(Job.exists?(job.id)).to be(false)
      expect(dir).not_to exist
    ensure
      FileUtils.rm_rf(dir) if defined?(dir) && dir
    end

    it "keeps the row when its artifact path is outside the upload root" do
      job = Job.create!(job_type: :file, status: :queued, submitter_key: submitter_key)
      root = Pathname.new(Dir.mktmpdir("notuploads"))
      dir = root.join(job.job_id)
      FileUtils.mkdir_p(dir)
      path = dir.join("genome.fasta")
      File.binwrite(path, ">test\nACGT\n")
      job.update!(genome_file_path: path.to_s)
      sign_in admin

      post "/admin/jobs/clear_queued"

      expect(response).to have_http_status(:ok)
      expect(Job.exists?(job.id)).to be(true)
      expect(path).to exist
      expect(JSON.parse(response.body)["failed"]).to eq(1)
    ensure
      FileUtils.rm_rf(root) if defined?(root) && root
    end

    it "no longer exposes the old API route" do
      post "/api/jobs/clear-queued"
      expect(response).to have_http_status(:not_found)
    end

    it "does not expose the unused generic job-creation route" do
      post "/api/jobs"
      expect(response).to have_http_status(:not_found)
    end
  end
end
