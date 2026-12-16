require "rails_helper"

RSpec.describe "Api::Jobs", type: :request do
  it "exposes the Track-A comparison fields on #show" do
    job = Job.create!(job_type: :file, status: :completed, claim_digest: claim_as!,
                      result_accession: "GCF_000146045.2",
                      similarity_score: 0.63, comparison_status: "completed")

    get "/api/jobs/#{job.job_id}"

    expect(response).to have_http_status(:ok)
    body = JSON.parse(response.body)
    expect(body["result_accession"]).to eq("GCF_000146045.2")
    expect(body["similarity_score"]).to eq(0.63)
    expect(body["comparison_status"]).to eq("completed")
    expect(body["comparison_ready"]).to be(true)
    expect(body["queue_ahead"]).to be_nil
  end

  it "says how many comparisons are ahead while one waits on the pipeline host" do
    job = Job.create!(job_type: :file, status: :running, claim_digest: claim_as!,
                      result_accession: "GCF_000146045.2", comparison_status: "running",
                      comparison_queue_ahead: 2)

    get "/api/jobs/#{job.job_id}"

    expect(JSON.parse(response.body)["queue_ahead"]).to eq(2)
  end

  it "sends the server's clock, and what a waiting VCF waits for without naming the other job" do
    running = Job.create!(job_type: :vcf_file, status: :running, started_at: 2.minutes.ago,
                          created_at: 3.minutes.ago, genome_filename: "someone_else.vcf.gz")
    job = Job.create!(job_type: :eukaryote_vcf, status: :queued, claim_digest: claim_as!)

    get "/api/jobs/#{job.job_id}"

    body = JSON.parse(response.body)
    expect(Time.zone.parse(body["checked_at"])).to be_within(5.seconds).of(Time.current)
    expect(body["queue_ahead"]).to eq(1)
    expect(body["queue_wait"]["running"]).to eq([ { "kind" => "human VCF", "started_at" => running.started_at.iso8601 } ])
    expect(response.body).not_to include(running.job_id, "someone_else")
  end

  it "reports comparison_ready false while the comparison is still pending" do
    genome = create(:genome,
                    accession_number: "GCF_000146045.2",
                    common_name: "baker's yeast",
                    species: "Saccharomyces cerevisiae",
                    sequence_length: "12157105",
                    chromosome_count: 17)
    genome.update_column(:genes, 6_002)
    job = Job.create!(job_type: :file, status: :running, claim_digest: claim_as!,
                      result_accession: genome.accession_number,
                      comparison_status: "pending")

    get "/api/jobs/#{job.job_id}"

    body = JSON.parse(response.body)
    expect(body["comparison_status"]).to eq("pending")
    expect(body["comparison_ready"]).to be(false)
    expect(body["status"]).to eq("running")
    expect(body["reference_genome"]).to include(
      "accession" => "GCF_000146045.2",
      "common_name" => "baker's yeast",
      "scientific_name" => "Saccharomyces cerevisiae",
      "sequence_length" => 12_157_105,
      "chromosome_count" => 17,
      "gene_count" => 6_002
    )
  end
end
