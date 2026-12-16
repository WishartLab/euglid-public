require "rails_helper"
require "fileutils"

# The table/export endpoints read the bounded variants.table.json artifact and
# do filtering/sorting/pagination in Ruby. VCF export + the lazy artifact build
# proxy to the bioservice, which we stub.
RSpec.describe "Api::Variants table/export", type: :request do
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!,
                genome_file_path: "/data/uploads/jobtbl/variants.vcf")
  end
  let(:upload_dir) { Rails.root.join("data", "uploads", job.job_id) }
  let(:table_path) { upload_dir.join("variants.table.json") }

  let(:table_json) do
    {
      "match_count" => 2,
      "significant_count" => 1,
      "not_in_db_count" => 5,
      "genotypes_available" => true,
      "rows" => [
        {
          "abs_pos" => 100, "abs_end" => 100, "chrom" => "chr1", "pos" => 100,
          "ref" => "A", "alt" => "G", "type" => "SNP", "qual" => 50.0, "significant" => true,
          "clinvar" => {
            "clinical_significance" => "Pathogenic", "gene_info" => "BRCA1:672",
            "disease_names" => "Breast cancer", "rs_id" => "rs1", "review_stars" => 2,
            "molecular_consequence" => "missense_variant", "variation_id" => 111
          },
          "genotype" => { "zygosity" => "heterozygous", "read_depth" => 30, "vaf" => 0.5, "genotype_quality" => 99 }
        },
        {
          "abs_pos" => 200, "abs_end" => 200, "chrom" => "chr2", "pos" => 200,
          "ref" => "C", "alt" => "T", "type" => "DEL", "qual" => 60.0, "significant" => false,
          "clinvar" => {
            "clinical_significance" => "Benign", "gene_info" => "GENE2:2",
            "disease_names" => "", "rs_id" => "rs2", "review_stars" => 1, "variation_id" => 222
          },
          "genotype" => { "zygosity" => "homozygous_alt", "read_depth" => 40, "vaf" => 1.0, "genotype_quality" => 80 }
        }
      ]
    }
  end

  def write_table!
    FileUtils.mkdir_p(upload_dir)
    File.write(table_path, table_json.to_json)
  end

  after do
    FileUtils.rm_rf(upload_dir) if upload_dir.to_s.include?("data/uploads/")
  end

  describe "GET /variants/table" do
    it "defaults to significant-only and returns counts" do
      write_table!
      get "/api/uploads/#{job.job_id}/variants/table"
      expect(response).to have_http_status(:ok)
      body = JSON.parse(response.body)
      expect(body["rows"].map { |r| r["pos"] }).to eq([ 100 ])
      expect(body["significant_count"]).to eq(1)
      expect(body["not_in_db_count"]).to eq(5)
    end

    it "includes benign matches when significance=all" do
      write_table!
      get "/api/uploads/#{job.job_id}/variants/table", params: { significance: "all" }
      body = JSON.parse(response.body)
      expect(body["rows"].map { |r| r["pos"] }).to match_array([ 100, 200 ])
    end

    it "filters by type" do
      write_table!
      get "/api/uploads/#{job.job_id}/variants/table", params: { significance: "all", types: "DEL" }
      body = JSON.parse(response.body)
      expect(body["rows"].map { |r| r["pos"] }).to eq([ 200 ])
    end

    it "lazily builds the table via the bioservice when the artifact is missing" do
      expect(BioServiceClient).to receive(:post).with(
        "/vcf/build_table",
        { vcf_file_path: job.genome_file_path },
        timeout: BioServiceClient::LOOKUP_TIMEOUT
      ) do
        write_table!
        { "table_path" => table_path.to_s }
      end

      get "/api/uploads/#{job.job_id}/variants/table"
      expect(response).to have_http_status(:ok)
      expect(JSON.parse(response.body)["match_count"]).to eq(2)
    end

    it "404s for an unknown job" do
      get "/api/uploads/nope/variants/table"
      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET /variants/export" do
    it "exports CSV of the filtered (significant) view" do
      write_table!
      get "/api/uploads/#{job.job_id}/variants/export", params: { format: "csv" }
      expect(response).to have_http_status(:ok)
      expect(response.media_type).to eq("text/csv")
      expect(response.body).to include("clinical_significance")
      expect(response.body.lines.first).to include(VariantResearchUse::HUMAN)
      expect(response.body).to include("Pathogenic")
      expect(response.body).not_to include("Benign") # significant-only default
    end

    it "exports VCF via the bioservice for the filtered positions" do
      write_table!
      expect(BioServiceClient).to receive(:post).with(
        "/vcf/export_vcf",
        { vcf_file_path: job.genome_file_path, abs_positions: [ 100 ] },
        timeout: BioServiceClient::LOOKUP_TIMEOUT
      ).and_return({ "vcf" => "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" })

      get "/api/uploads/#{job.job_id}/variants/export", params: { format: "vcf" }
      expect(response).to have_http_status(:ok)
      expect(response.body).to include("##fileformat")
      expect(response.body).to include("##EUGLIDResearchUse=#{VariantResearchUse::HUMAN}")
    end

    it "rejects an unknown export format" do
      write_table!
      get "/api/uploads/#{job.job_id}/variants/export", params: { format: "xlsx" }
      expect(response).to have_http_status(:bad_request)
    end
  end
end
