require "rails_helper"

# A FASTA submission may name an NCBI assembly accession instead of uploading a
# file. The request records it and returns; the worker downloads the assembly
# (GenomeAccessionFetch).
RSpec.describe "FASTA submissions by NCBI accession", type: :request do
  around do |example|
    Dir.mktmpdir("accession_jobs") do |root|
      @uploads = Pathname.new(root)
      example.run
    end
  end

  before do
    allow(JobArtifacts).to receive(:uploads_root).and_return(@uploads)
    allow(FileAnnotationJob).to receive(:perform_async)
  end

  def created_job
    Job.find_by!(job_id: response.parsed_body.fetch("job_id"))
  end

  it "creates a queued FASTA job for the accession and hands it to the worker" do
    post "/api/jobs/file", params: { genome_accession: " gcf_000146045.2 ", precheck: "true" }

    expect(response).to have_http_status(:created)
    job = created_job
    expect(job).to have_attributes(job_type: "file", status: "queued", genome_accession: "GCF_000146045.2",
                                   genome_filename: "GCF_000146045.2", genome_file_path: nil,
                                   precheck_state: Job::PRECHECK_SCANNING)
    expect(response.parsed_body["genome_accession"]).to eq("GCF_000146045.2")
    expect(File.directory?(@uploads.join(job.job_id))).to be(true)
    expect(FileAnnotationJob).to have_received(:perform_async).with(job.job_id)
  end

  it "records that the genome is not to be sent to Hugging Face, when asked" do
    post "/api/jobs/file", params: { genome_accession: "GCF_000146045.2", precheck: "true", helixer_opt_out: "true" }
    expect(created_job.helixer_opt_out).to be(true)

    post "/api/jobs/file", params: { genome_accession: "GCF_000146045.2", precheck: "true" }
    expect(created_job.helixer_opt_out).to be(false)
  end

  it "refuses what is not an assembly accession, saying what one looks like" do
    expect { post "/api/jobs/file", params: { genome_accession: "NC_001224.1" } }.not_to change(Job, :count)

    expect(response).to have_http_status(:unprocessable_content)
    expect(response.parsed_body["error"]).to eq(
      "“NC_001224.1” is not an NCBI assembly accession. Give one such as GCF_000146045.2: " \
      "GCF_ or GCA_, nine digits, a dot and the version."
    )
    expect(FileAnnotationJob).not_to have_received(:perform_async)
  end

  it "refuses an accession beside a file" do
    upload = Rack::Test::UploadedFile.new(StringIO.new("x"), "application/gzip", original_filename: "genome.fna.gz")

    expect do
      post "/api/jobs/file", params: { genome_accession: "GCF_000146045.2", genome_file: upload }
    end.not_to change(Job, :count)

    expect(response).to have_http_status(:bad_request)
    expect(response.parsed_body["error"]).to eq("Give either a genome file or an NCBI accession, not both")
  end

  it "refuses the options of a human VCF" do
    expect do
      post "/api/jobs/file", params: { genome_accession: "GCF_000146045.2", source_build: "GRCh37" }
    end.not_to change(Job, :count)

    expect(response).to have_http_status(:bad_request)
    expect(response.parsed_body["error"]).to eq("source_build apply only to a human VCF upload")
  end

  it "leaves no job or directory behind when the job cannot be handed over" do
    allow(FileAnnotationJob).to receive(:perform_async).and_raise(StandardError, "Redis is unreachable")

    expect { post "/api/jobs/file", params: { genome_accession: "GCF_000146045.2" } }.not_to change(Job, :count)

    expect(response).to have_http_status(:internal_server_error)
    expect(Dir.children(@uploads)).to be_empty
  end

  it "lets a cancel remove the directory the download goes to" do
    post "/api/jobs/file", params: { genome_accession: "GCF_000146045.2" }
    job = created_job
    File.write(@uploads.join(job.job_id, "ncbi-GCF_000146045.2.zip.partial.zip"), "PK")

    post "/api/jobs/#{job.job_id}/cancel"

    expect(response).to have_http_status(:ok)
    expect(job.reload).to be_cancelled
    expect(File.exist?(@uploads.join(job.job_id))).to be(false)
  end
end
