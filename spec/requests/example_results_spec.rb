require "rails_helper"

RSpec.describe "Stored example results", type: :request do
  it "sends the FASTA example directly to its comparison result" do
    job = Job.new(job_id: "job_fasta_example", job_type: :file, status: :completed)
    allow(ExampleResult).to receive(:fetch!).with("fasta").and_return(job)

    get "/examples/fasta/results"

    expect(response).to redirect_to("/results/#{job.job_id}")
  end

  it "sends the VCF example directly to its variant result" do
    job = Job.new(job_id: "job_vcf_example", job_type: :vcf_file, status: :completed)
    allow(ExampleResult).to receive(:fetch!).with("vcf").and_return(job)

    get "/examples/vcf/results"

    expect(response).to redirect_to("/variants/#{job.job_id}")
  end

  it "sends the other-eukaryote example to its variant result" do
    job = Job.new(job_id: "job_euk_example", job_type: :eukaryote_vcf, status: :completed)
    allow(ExampleResult).to receive(:fetch!).with("eukaryote_vcf").and_return(job)

    get "/examples/eukaryote_vcf/results"

    expect(response).to redirect_to("/variants/#{job.job_id}")
  end

  it "returns to the other-eukaryote form when that example is unavailable" do
    allow(ExampleResult).to receive(:fetch!).and_raise(ExampleResult::Unavailable, "missing")

    get "/examples/eukaryote_vcf/results"

    expect(response).to redirect_to("/variants?tab=eukaryote_vcf")
  end

  it "returns to the relevant form when a stored result is unavailable" do
    allow(ExampleResult).to receive(:fetch!)
      .and_raise(ExampleResult::Unavailable, "missing")

    get "/examples/vcf/results"

    expect(response).to redirect_to("/variants?tab=vcf")
    expect(flash[:alert]).to match(/temporarily unavailable/i)
  end
end
