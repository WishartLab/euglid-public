require "rails_helper"
require "zlib"
require "stringio"

# Job-scoped serving of the per-submission comparison artifact the bioservice
# writes into data/uploads/<job_id>/comparison.json for a Track-A match.
RSpec.describe "Api::Submissions comparison", type: :request do
  let(:job_id) { "job_#{SecureRandom.hex(4)}" }
  let(:dir) { Rails.root.join("data", "uploads", job_id) }

  after { FileUtils.rm_rf(dir) }

  it "tells the results page whether candidate genes exist before it fetches them" do
    token = SecureRandom.urlsafe_base64(32)
    job = Job.create!(job_id: job_id, job_type: :file, status: :completed,
                      claim_digest: Digest::SHA256.hexdigest(token))
    FileUtils.mkdir_p(dir)
    job.update!(genome_file_path: dir.join("genome.fasta").to_s)
    claim_as!(token)

    get "/api/jobs/#{job_id}"
    expect(response.parsed_body["candidate_genes_available"]).to be(false)

    File.write(dir.join("genes.json"), '{"format":"submission-genes-v2","genes":[]}')
    get "/api/jobs/#{job_id}"
    expect(response.parsed_body["candidate_genes_available"]).to be(true)
  end

  it "tells the results page whether the upload's own map exists" do
    token = SecureRandom.urlsafe_base64(32)
    job = Job.create!(job_id: job_id, job_type: :file, status: :completed,
                      claim_digest: Digest::SHA256.hexdigest(token))
    FileUtils.mkdir_p(dir)
    job.update!(genome_file_path: dir.join("genome.fasta").to_s)
    claim_as!(token)

    get "/api/jobs/#{job_id}"
    expect(response.parsed_body["submission_map_available"]).to be(false)

    File.write(dir.join("submission.cgview.json"), '{"format":"submission-map-v1","cgview":{}}')
    get "/api/jobs/#{job_id}"
    expect(response.parsed_body["submission_map_available"]).to be(true)
  end

  it "serves the submission map, compressed, only to an authorized reader of a completed result" do
    token = SecureRandom.urlsafe_base64(32)
    Job.create!(job_id: job_id, job_type: :file, status: :completed,
                claim_digest: Digest::SHA256.hexdigest(token))
    FileUtils.mkdir_p(dir)
    payload = { format: "submission-map-v1", cgview: { sequence: { contigs: Array.new(300) { |i| { name: "ctg_#{i}", length: 1000 } } } } }
    File.write(dir.join("submission.cgview.json"), payload.to_json)
    get "/api/uploads/#{job_id}/submission-map"
    expect(response).to have_http_status(:not_found)

    claim_as!(token)
    get "/api/uploads/#{job_id}/submission-map"
    expect(response).to have_http_status(:not_found) # no completion marker yet

    File.write(dir.join("comparison.metadata.json"), { report_format: "assembly-report-v4" }.to_json)
    get "/api/uploads/#{job_id}/submission-map", headers: { "Accept-Encoding" => "gzip" }
    expect(response).to have_http_status(:ok)
    expect(response.headers["Content-Encoding"]).to eq("gzip")
    expect(response.headers["Cache-Control"]).to include("no-store")
    expect(JSON.parse(Zlib::GzipReader.new(StringIO.new(response.body)).read)["format"]).to eq("submission-map-v1")

    get "/api/uploads/#{job_id}/artifacts/submission.cgview.json"
    expect(response).to have_http_status(:ok)
    expect(response.headers["Content-Disposition"]).to include("attachment")
  end

  it "tells the results page when an anonymous result will be removed" do
    token = SecureRandom.urlsafe_base64(32)
    finished = Time.zone.parse("2026-10-05T21:40:00Z")
    Job.create!(job_id: job_id, job_type: :file, status: :completed, completed_at: finished,
                claim_digest: Digest::SHA256.hexdigest(token))
    claim_as!(token)

    get "/api/jobs/#{job_id}"
    expect(Time.zone.parse(response.parsed_body["expires_at"])).to eq(finished + JobRetention.anonymous_window)
  end

  it "serves candidate genes only to a reader authorized for the submission" do
    token = SecureRandom.urlsafe_base64(32)
    Job.create!(job_id: job_id, job_type: :file, status: :completed,
                claim_digest: Digest::SHA256.hexdigest(token))
    FileUtils.mkdir_p(dir)
    File.write(dir.join("genes.json"), '{"format":"submission-genes-v1","genes":[]}')
    get "/api/uploads/#{job_id}/genes"
    expect(response).to have_http_status(:not_found)

    claim_as!(token)
    get "/api/uploads/#{job_id}/genes"
    expect(response).to have_http_status(:ok)
    expect(response.body).to include("submission-genes-v1")
    expect(response.headers["Cache-Control"]).to include("no-store")

    File.delete(dir.join("genes.json"))
    get "/api/uploads/#{job_id}/genes"
    expect(response).to have_http_status(:not_found)
  end

  describe "the comparison and its metadata" do
    let(:token) { SecureRandom.urlsafe_base64(32) }
    let(:metadata) do
      { software_versions: { minimap2: "2.28-r1209", miniprot: nil },
        pipeline_parameters: { preset: "asm20", gene_projection: { min_coverage: 0.9 } } }
    end

    before do
      Job.create!(job_id: job_id, job_type: :file, status: :completed,
                  claim_digest: Digest::SHA256.hexdigest(token))
      FileUtils.mkdir_p(dir)
    end

    def write_artifacts!
      File.write(dir.join("comparison.json"), '{"format":"cgview-comparative-v1"}')
      File.write(dir.join("comparison.metadata.json"), metadata.to_json)
    end

    # Both were served to anyone holding the job id until 2026-12.
    it "answers a stranger as if the submission did not exist" do
      write_artifacts!

      %w[comparison comparison/metadata].each do |path|
        get "/api/uploads/#{job_id}/#{path}"
        expect(response).to have_http_status(:not_found)
        expect(response.body).not_to include("cgview-comparative-v1", "minimap2")
      end

      claim_as! # another browser, with submissions of its own
      %w[comparison comparison/metadata].each do |path|
        get "/api/uploads/#{job_id}/#{path}"
        expect(response).to have_http_status(:not_found)
      end
    end

    it "serves both to the submitter, uncached" do
      write_artifacts!
      claim_as!(token)

      get "/api/uploads/#{job_id}/comparison"
      expect(response).to have_http_status(:ok)
      expect(response.body).to include("cgview-comparative-v1")
      expect(response.headers["Cache-Control"]).to include("no-store")

      get "/api/uploads/#{job_id}/comparison/metadata"
      expect(response).to have_http_status(:ok)
      expect(response.parsed_body).to eq(metadata.deep_stringify_keys)
      expect(response.headers["Cache-Control"]).to include("no-store")
    end

    it "serves the published example to everyone" do
      write_artifacts!
      allow(ExampleResult).to receive(:public_job?).and_return(true)

      get "/api/uploads/#{job_id}/comparison"
      expect(response).to have_http_status(:ok)
    end

    it "404s for the submitter when an artifact is absent, as for results saved before it was written" do
      claim_as!(token)

      %w[comparison comparison/metadata].each do |path|
        get "/api/uploads/#{job_id}/#{path}"
        expect(response).to have_http_status(:not_found)
      end
    end
  end

  it "404s for a job_id that fails the safe-name guard" do
    get "/api/uploads/bad-id/comparison" # hyphen is rejected by JOB_ID_RE
    expect(response).to have_http_status(:not_found)
  end
end

RSpec.describe "Assembly report downloads", type: :request do
  let(:token) { SecureRandom.urlsafe_base64(32) }
  let(:job) { Job.create!(job_id: "job_#{SecureRandom.hex(4)}", job_type: :file, status: :completed, claim_digest: Digest::SHA256.hexdigest(token)) }
  let(:directory) { Rails.root.join("data", "uploads", job.job_id) }
  after { FileUtils.rm_rf(directory) }

  it "authorizes reports and allowlisted downloads, including after FASTA deletion" do
    FileUtils.mkdir_p(directory)
    File.write(directory.join("assembly.report.json"), { format: "assembly-report-v1" }.to_json)
    File.write(directory.join("alignment.paf"), "raw PAF\n")
    get "/api/uploads/#{job.job_id}/assembly-report"
    expect(response).to have_http_status(:not_found)
    get "/api/uploads/#{job.job_id}/artifacts/alignment.paf"
    expect(response).to have_http_status(:not_found)
    claim_as!(token)
    get "/api/uploads/#{job.job_id}/assembly-report"
    expect(response).to have_http_status(:not_found)
    File.write(directory.join("comparison.metadata.json"), { report_format: "assembly-report-v1" }.to_json)
    get "/api/uploads/#{job.job_id}/assembly-report"
    expect(response.parsed_body["format"]).to eq("assembly-report-v1")
    get "/api/uploads/#{job.job_id}/artifacts/alignment.paf"
    expect(response).to have_http_status(:ok)
    expect(response.body).to eq("raw PAF\n")
    expect(response.headers["Content-Disposition"]).to include("attachment")
    expect(response.headers["Cache-Control"]).to include("no-store")
    File.write(directory.join("assembly_differences.bedpe"), "#chrom1\tstart1\n")
    get "/api/uploads/#{job.job_id}/artifacts/assembly_differences.bedpe"
    expect(response).to have_http_status(:ok)
    expect(response.headers["Content-Disposition"]).to include("assembly_differences.bedpe")
    File.write(directory.join("transferred_proteins.faa"), ">candidate_1 gene=ACT1\nMAAA\n")
    get "/api/uploads/#{job.job_id}/artifacts/transferred_proteins.faa"
    expect(response).to have_http_status(:ok)
    expect(response.body).to eq(">candidate_1 gene=ACT1\nMAAA\n")
    File.write(directory.join("busco_full_table.tsv"), "# Busco id\tStatus\n")
    get "/api/uploads/#{job.job_id}/artifacts/busco_full_table.tsv"
    expect(response).to have_http_status(:ok)
    File.write(directory.join("contamination.tsv"), "sequence\tlength\n")
    get "/api/uploads/#{job.job_id}/artifacts/contamination.tsv"
    expect(response).to have_http_status(:ok)
    expect(response.media_type).to eq("text/tab-separated-values")
    get "/api/uploads/#{job.job_id}/artifacts/genome.fasta"
    expect(response).to have_http_status(:not_found)
    get "/api/uploads/#{job.job_id}/artifacts/protein_alignment.gff3"
    expect(response).to have_http_status(:not_found)
  end

  it "negotiates gzip for the report JSON and leaves downloads as stored" do
    FileUtils.mkdir_p(directory)
    report = { format: "assembly-report-v2", alignment: { upload: { contigs: Array.new(200) { |i| { name: "contig_#{i}" } } } } }
    File.write(directory.join("assembly.report.json"), report.to_json)
    File.write(directory.join("comparison.metadata.json"), { report_format: "assembly-report-v2" }.to_json)
    claim_as!(token)

    get "/api/uploads/#{job.job_id}/assembly-report", headers: { "Accept-Encoding" => "gzip" }
    expect(response.headers["Content-Encoding"]).to eq("gzip")
    expect(response.headers["Vary"]).to include("Accept-Encoding")
    expect(response.headers["Cache-Control"]).to include("no-store")
    expect(JSON.parse(Zlib::GzipReader.new(StringIO.new(response.body)).read)).to eq(JSON.parse(report.to_json))

    get "/api/uploads/#{job.job_id}/assembly-report", headers: { "Accept-Encoding" => "identity" }
    expect(response.headers["Content-Encoding"]).to be_nil
    expect(response.parsed_body["format"]).to eq("assembly-report-v2")

    get "/api/uploads/#{job.job_id}/artifacts/assembly.report.json", headers: { "Accept-Encoding" => "gzip" }
    expect(response).to have_http_status(:ok)
    expect(response.headers["Content-Encoding"]).to be_nil
  end

  it "serves the unaligned-region table once complete, to the owner and through a share link" do
    job.update!(completed_at: Time.current)
    FileUtils.mkdir_p(directory)
    File.write(directory.join("unaligned_regions.tsv"), "side\tsequence\tstart\tend\n")
    claim_as!(token)
    get "/api/uploads/#{job.job_id}/artifacts/unaligned_regions.tsv"
    expect(response).to have_http_status(:not_found)

    File.write(directory.join("comparison.metadata.json"), { report_format: "assembly-report-v2" }.to_json)
    get "/api/uploads/#{job.job_id}/artifacts/unaligned_regions.tsv"
    expect(response).to have_http_status(:ok)
    expect(response.media_type).to eq("text/tab-separated-values")

    post "/jobs/#{job.job_id}/share"
    share_token = response.parsed_body.fetch("path").split("#", 2).last
    cookies.delete(JobClaim::COOKIE.to_s)
    get "/api/uploads/#{job.job_id}/artifacts/unaligned_regions.tsv"
    expect(response).to have_http_status(:not_found)
    post "/share/access", params: { token: share_token }, as: :json
    get "/api/uploads/#{job.job_id}/artifacts/unaligned_regions.tsv"
    expect(response).to have_http_status(:ok)
    expect(response.body).to start_with("side\tsequence")
  end
end
