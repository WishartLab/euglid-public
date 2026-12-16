require "rails_helper"

RSpec.describe CacheWarmer do
  let(:warmer) { described_class.new(base_url: "https://warm.example.test") }

  def with_examples(fasta:, vcf:, eukaryote_vcf: nil)
    allow(ExampleResult).to receive(:job_id_for).with("fasta").and_return(fasta)
    allow(ExampleResult).to receive(:job_id_for).with("vcf").and_return(vcf)
    allow(ExampleResult).to receive(:job_id_for).with("eukaryote_vcf").and_return(eukaryote_vcf)
  end

  describe "#paths" do
    it "lists the forms, both examples and the API calls the example pages make" do
      job = Job.create!(job_type: :vcf_file, status: :completed, completed_at: Time.current)
      run = AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                                annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
      with_examples(fasta: "job_fasta00000", vcf: job.job_id)

      expect(warmer.paths).to eq([
        "/", "/annotate", "/variants",
        "/results/job_fasta00000", "/api/jobs/job_fasta00000", "/api/uploads/job_fasta00000/genes",
        "/variants/#{job.job_id}", "/api/jobs/#{job.job_id}/analysis_run", "/api/gene_panels",
        "/api/analysis_runs/#{run.id}/variants?scope=candidates&page=1&per_page=50",
        "/api/analysis_runs/#{run.id}/leading_candidates",
        "/api/analysis_runs/#{run.id}/clinvar_changes",
        "/api/analysis_runs/#{run.id}/map/candidates/manifest"
      ])
    end

    it "warms the other-eukaryote example's summary, density and map once it is configured" do
      with_examples(fasta: nil, vcf: nil, eukaryote_vcf: "job_euk000000")

      expect(warmer.paths).to eq(%w[
        / /annotate /variants
        /variants/job_euk000000 /api/eukaryote_variants/job_euk000000
        /api/eukaryote_variants/job_euk000000/density /api/eukaryote_variants/job_euk000000/map/manifest
      ])
    end

    it "warms only the forms when no example is configured" do
      with_examples(fasta: nil, vcf: nil)

      expect(warmer.paths).to eq(%w[/ /annotate /variants])
    end
  end

  describe "#run" do
    let(:http) { instance_double(Net::HTTP) }

    before do
      allow(Net::HTTP).to receive(:start).and_yield(http)
      stub_const("CacheWarmer::RETRY_DELAY", 0)
    end

    it "reports each path's status and keeps going past a failure, never raising" do
      ok = instance_double(Net::HTTPOK, code: "200")
      missing = instance_double(Net::HTTPNotFound, code: "404")
      allow(http).to receive(:request).and_return(ok, missing)
      allow(Net::HTTP).to receive(:start).with("warm.example.test", 443, hash_including(use_ssl: true))
                                         .and_yield(http)
      allow(Net::HTTP).to receive(:start).with("down.example.test", any_args).and_raise(Errno::ECONNREFUSED)

      results = warmer.run(%w[/ /gone])
      expect(results.map(&:status)).to eq([ 200, 404 ])
      expect(results.map(&:ok?)).to eq([ true, false ])

      down = described_class.new(base_url: "https://down.example.test").run(%w[/])
      expect(down.first.error).to include("ECONNREFUSED")
      expect(down.first).not_to be_ok
    end

    it "retries once after a gateway answer, as nginx gives while Puma comes back" do
      gateway = instance_double(Net::HTTPBadGateway, code: "502")
      ok = instance_double(Net::HTTPOK, code: "200")
      allow(http).to receive(:request).and_return(gateway, ok)

      result = warmer.run(%w[/variants]).first
      expect(result.status).to eq(200)
      expect(http).to have_received(:request).twice
    end

    it "sends the path and query it was given" do
      ok = instance_double(Net::HTTPOK, code: "200")
      allow(http).to receive(:request) do |request|
        expect(request.path).to eq("/api/analysis_runs/7/variants?scope=candidates&page=1&per_page=50")
        ok
      end

      warmer.run([ "/api/analysis_runs/7/variants?scope=candidates&page=1&per_page=50" ])
      expect(http).to have_received(:request).once
    end
  end
end
