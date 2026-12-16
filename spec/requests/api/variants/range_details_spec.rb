require "rails_helper"

# The range/details endpoints proxy to the bioservice, which reads the job's
# normalized VCF (the user's actual variants) rather than the global ClinVar
# table. These specs stub BioServiceClient so they don't need a running service.
RSpec.describe "Api::Variants range/details proxy", type: :request do
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!,
                genome_file_path: "/data/uploads/jobx/variants.vcf")
  end

  describe "GET /api/uploads/:job_id/variants/range" do
    it "proxies the abs range + types to the bioservice and returns its JSON" do
      expect(BioServiceClient).to receive(:post).with(
        "/vcf/range",
        hash_including(
          vcf_file_path: "/data/uploads/jobx/variants.vcf",
          abs_start: 100, abs_end: 500, max_variants: 2000, types: %w[SNP DEL]
        ),
        timeout: BioServiceClient::LOOKUP_TIMEOUT
      ).and_return({ "count" => 1, "columns" => {} })

      get "/api/uploads/#{job.job_id}/variants/range",
          params: { absStart: 100, absEnd: 500, max: 2000, types: "SNP,DEL" }

      expect(response).to have_http_status(:ok)
      expect(JSON.parse(response.body)["count"]).to eq(1)
    end

    it "400s when absStart/absEnd are missing" do
      get "/api/uploads/#{job.job_id}/variants/range", params: { absStart: 100 }
      expect(response).to have_http_status(:bad_request)
    end

    it "502s when the bioservice errors" do
      allow(BioServiceClient).to receive(:post).and_raise(BioServiceClient::Error.new("boom"))
      get "/api/uploads/#{job.job_id}/variants/range", params: { absStart: 1, absEnd: 2 }
      expect(response).to have_http_status(:bad_gateway)
    end

    it "404s for an unknown job" do
      get "/api/uploads/nope/variants/range", params: { absStart: 1, absEnd: 2 }
      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET /api/uploads/:job_id/variants/details" do
    it "proxies parsed positions to the bioservice and returns its JSON" do
      expect(BioServiceClient).to receive(:post).with(
        "/vcf/details",
        { vcf_file_path: "/data/uploads/jobx/variants.vcf", abs_positions: [ 100, 250 ] },
        timeout: BioServiceClient::LOOKUP_TIMEOUT
      ).and_return({ "variants" => [ { "abs_pos" => 100 } ] })

      get "/api/uploads/#{job.job_id}/variants/details", params: { positions: "100,250" }

      expect(response).to have_http_status(:ok)
      expect(JSON.parse(response.body)["variants"].first["abs_pos"]).to eq(100)
    end

    it "400s when positions is missing" do
      get "/api/uploads/#{job.job_id}/variants/details"
      expect(response).to have_http_status(:bad_request)
    end
  end
end
