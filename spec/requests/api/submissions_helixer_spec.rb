require "rails_helper"
require "zlib"
require "stringio"

# What the results page reads about Helixer: the prediction's state on the
# job, its predictions and map layer once it has completed, its downloads, and
# what cancelling a submission does while Helixer runs.
RSpec.describe "Api::Submissions Helixer", type: :request do
  let(:job_id) { "job_#{SecureRandom.hex(6)}" }
  let(:dir) { Rails.root.join("data", "uploads", job_id) }
  let(:token) { SecureRandom.urlsafe_base64(32) }
  let!(:job) do
    FileUtils.mkdir_p(dir)
    File.write(dir.join("genome.fasta"), ">c1\nACGT\n")
    File.write(dir.join("comparison.metadata.json"), { report_format: "assembly-report-v4" }.to_json)
    Job.create!(job_id: job_id, job_type: :file, status: :completed, comparison_status: "completed",
                completed_at: Time.current, genome_file_path: dir.join("genome.fasta").to_s,
                claim_digest: Digest::SHA256.hexdigest(token))
  end
  let!(:prediction) { HelixerPrediction.create!(job: job, state: "running", lineage: "fungi", step: "Predicting genes on the GPU") }

  after { FileUtils.rm_rf(dir) }

  def write_helixer
    File.write(dir.join("helixer.json"), { format: "submission-helixer-v1", genes: [] }.to_json)
    File.write(dir.join("helixer.cgview.json"), { format: "submission-map-layer-v1", features: [] }.to_json)
    File.write(dir.join("helixer.gff3"), "##gff-version 3\n")
    File.write(dir.join("gene_models.gff3"), "##gff-version 3\n")
    File.write(dir.join("helixer.run.json"), "{}")
  end

  it "reports the prediction's state on the job, and nothing for results from before Helixer" do
    claim_as!(token)
    get "/api/jobs/#{job_id}"
    expect(response.parsed_body["helixer"]).to include("status" => "running", "step" => "Predicting genes on the GPU",
                                                       "lineage" => "fungi")

    prediction.update!(state: "unavailable", reason: "Helixer has models for fungi, land plants, vertebrates and other animals only")
    get "/api/jobs/#{job_id}"
    expect(response.parsed_body["helixer"]).to include("status" => "unavailable", "reason" => a_string_including("fungi"))

    prediction.destroy!
    get "/api/jobs/#{job_id}"
    expect(response.parsed_body["helixer"]).to be_nil
  end

  it "serves the predictions and map layer, compressed, only once the prediction has completed" do
    write_helixer
    get "/api/uploads/#{job_id}/helixer"
    expect(response).to have_http_status(:not_found) # not an authorized reader

    claim_as!(token)
    get "/api/uploads/#{job_id}/helixer"
    expect(response).to have_http_status(:not_found) # still running: files may be part-written
    get "/api/uploads/#{job_id}/helixer-map"
    expect(response).to have_http_status(:not_found)

    prediction.update!(state: "completed")
    get "/api/uploads/#{job_id}/helixer", headers: { "Accept-Encoding" => "gzip" }
    expect(response).to have_http_status(:ok)
    expect(response.headers["Content-Encoding"]).to eq("gzip")
    expect(JSON.parse(Zlib::GzipReader.new(StringIO.new(response.body)).read)["format"]).to eq("submission-helixer-v1")
    get "/api/uploads/#{job_id}/helixer-map"
    expect(response.parsed_body["format"]).to eq("submission-map-layer-v1")
  end

  it "offers Helixer's files as downloads only once the prediction has completed" do
    write_helixer
    claim_as!(token)
    %w[gene_models.gff3 helixer.gff3 helixer.json helixer.run.json].each do |name|
      get "/api/uploads/#{job_id}/artifacts/#{name}"
      expect(response).to have_http_status(:not_found)
    end

    prediction.update!(state: "completed")
    %w[gene_models.gff3 helixer.gff3 helixer.json helixer.run.json].each do |name|
      get "/api/uploads/#{job_id}/artifacts/#{name}"
      expect(response).to have_http_status(:ok)
      expect(response.headers["Content-Disposition"]).to include("attachment")
    end
    get "/api/uploads/#{job_id}/artifacts/helixer.log"
    expect(response).to have_http_status(:not_found)
  end

  describe "cancelling while Helixer runs" do
    before do
      job.update!(status: :running, comparison_status: "running", completed_at: nil)
      claim_as!(token)
    end

    it "stops both on their hosts and leaves the files until they have" do
      expect(ReferenceComparisonCancelJob).to receive(:perform_async).with(job_id)
      expect(HelixerCancelJob).to receive(:perform_async).with(job_id)
      post "/api/jobs/#{job_id}/cancel"
      expect(response).to have_http_status(:ok)
      expect(Dir.exist?(dir)).to be(true)
    end

    it "frees the upload to Helixer's cancel when no comparison is running" do
      job.update!(comparison_status: "pending")
      expect(ReferenceComparisonCancelJob).not_to receive(:perform_async)
      expect(HelixerCancelJob).to receive(:perform_async).with(job_id)
      post "/api/jobs/#{job_id}/cancel"
      expect(prediction.reload.comparison_released_at).to be_present
      expect(Dir.exist?(dir)).to be(true)
    end

    it "removes the files at once when neither runs" do
      job.update!(comparison_status: "pending")
      prediction.update!(state: "unavailable")
      expect(HelixerCancelJob).not_to receive(:perform_async)
      post "/api/jobs/#{job_id}/cancel"
      expect(Dir.exist?(dir)).to be(false)
    end
  end
end
