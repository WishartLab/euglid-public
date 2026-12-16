require "rails_helper"

# Progress the bioservice reports into a Job row while a pipeline runs.
RSpec.describe "Api::Internal::Jobs", type: :request do
  let(:secret) { "test-secret" }
  let(:auth) { { "X-Bio-Service-Secret" => secret } }
  let(:job) { Job.create!(job_type: :file, status: :running) }

  before do
    allow(ENV).to receive(:fetch).and_call_original
    allow(ENV).to receive(:fetch).with("BIO_SERVICE_SECRET", nil).and_return(secret)
  end

  def progress(job_id, payload, headers: auth)
    patch "/api/internal/jobs/#{job_id}/progress", params: payload, headers: headers, as: :json
  end

  describe "PATCH /api/internal/jobs/:job_id/progress" do
    it "merges chromosome labels discovered while preparing the reference" do
      job.update!(reference_details: { "accession" => "GCF_X.1", "common_name" => "test" })

      progress(
        job.job_id,
        { progress: 70, current_step: "Reference genome ready",
          reference_details: { chromosome_names: %w[1 X MT] } }
      )

      expect(response).to have_http_status(:ok)
      job.reload
      expect(job.progress).to eq(70)
      expect(job.reference_details).to include(
        "accession" => "GCF_X.1",
        "common_name" => "test",
        "chromosome_names" => %w[1 X MT]
      )
    end

    it "replaces the catalogue's summary length with the aligned reference FASTA's" do
      job.update!(reference_details: { "accession" => "GCF_000146045.2", "sequence_length" => 12_071_326 })

      progress(job.job_id, { progress: 70, reference_details: { chromosome_names: %w[I MT], sequence_length: 12_157_105 } })
      expect(job.reload.reference_details).to include("sequence_length" => 12_157_105, "chromosome_names" => %w[I MT])
      expect(ReferenceGenomeSummary.for_job(job.tap { _1.update!(result_accession: "GCF_000146045.2") })["sequence_length"])
        .to eq(12_157_105)

      progress(job.job_id, { progress: 71, reference_details: { chromosome_names: %w[I MT], sequence_length: "junk" } })
      expect(job.reload.reference_details["sequence_length"]).to eq(12_157_105)
    end

    it "takes a waiting comparison out of the queue when the host reports it started" do
      job.update!(comparison_status: "running", comparison_queue_ahead: 2,
                  current_step: "Waiting for 2 other comparisons to finish")

      progress(job.job_id, { progress: 64, current_step: "Reading local reference GCF_X.1" })

      expect(response).to have_http_status(:ok)
      expect(job.reload.comparison_queue_ahead).to be_nil
      expect(job.current_step).to eq("Reading local reference GCF_X.1")
    end

    it "404s for an unknown job" do
      progress("nope", { progress: 5 })
      expect(response).to have_http_status(:not_found)
    end

    it "401s without the shared secret" do
      progress(job.job_id, { progress: 5 }, headers: {})
      expect(response).to have_http_status(:unauthorized)
    end
  end

  # The bioservice once POSTed asynchronous de novo results here.
  it "no longer routes a completion callback" do
    post "/api/internal/jobs/#{job.job_id}/complete", params: { success: true }, headers: auth, as: :json
    expect(response).to have_http_status(:not_found)
  end
end
