require "rails_helper"
require "fileutils"

# variants#genes returns the genes (from the reference genome already in Postgres)
# that contain at least one of the map's SIGNIFICANT variants. It reads the
# significant rows from variants.table.json, maps each row's chrom -> NC accession
# via the manifest's contig_accessions, and overlap-queries the genes table.
RSpec.describe "Api::Variants genes", type: :request do
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, claim_digest: claim_as!,
                genome_file_path: "/data/uploads/jobgenes/variants.vcf")
  end
  let(:upload_dir) { Rails.root.join("data", "uploads", job.job_id) }

  # A test reference accession proves the endpoint keys off the manifest, not the
  # hardcoded human constant.
  let(:genome_accession) { "GCF_TESTHUMAN.1" }

  let(:manifest_json) do
    {
      "genome_accession" => genome_accession,
      "contig_accessions" => { "chr1" => "NC_T1", "chr17" => "NC_T17" }
    }
  end

  let(:table_json) do
    {
      "match_count" => 4, "significant_count" => 3, "not_in_db_count" => 0,
      "rows" => [
        # significant SNPs in SIGGENE (chr1:1-1000)
        sig_row(chrom: "chr1", pos: 500, type: "SNP"),
        sig_row(chrom: "chr1", pos: 600, type: "SNP"),
        # significant DEL in BRCA1 (chr17)
        sig_row(chrom: "chr17", pos: 43_100_000, type: "DEL"),
        # benign match in BENGENE (chr1:4000-6000) — must NOT pull its gene in
        { "abs_pos" => 9, "chrom" => "chr1", "pos" => 5000, "ref" => "C", "alt" => "T",
          "type" => "SNP", "significant" => false, "clinvar" => { "gene_info" => "BEN:2" } }
      ]
    }
  end

  def sig_row(chrom:, pos:, type:)
    { "abs_pos" => pos, "chrom" => chrom, "pos" => pos, "ref" => "A", "alt" => "G",
      "type" => type, "significant" => true,
      "clinvar" => { "clinical_significance" => "Pathogenic", "gene_info" => "G:1" } }
  end

  def write_artifacts!
    FileUtils.mkdir_p(upload_dir)
    File.write(upload_dir.join("variants.table.json"), table_json.to_json)
    File.write(upload_dir.join("variants.manifest.json"), manifest_json.to_json)
  end

  before do
    # SIGGENE — overlaps the significant chr1 SNPs (and a duplicate row to prove dedup)
    create(:gene, genome_accession: genome_accession, chromosome_accession: "NC_T1",
                  gene_id: 111, symbol: "SIGGENE", start: 1, stop: 1000,
                  orientation: "plus", gene_type: "PROTEIN_CODING")
    create(:gene, genome_accession: genome_accession, chromosome_accession: "NC_T1",
                  gene_id: 111, symbol: "SIGGENE", start: 1, stop: 1000,
                  orientation: "plus", gene_type: "PROTEIN_CODING")
    # BENGENE — overlaps ONLY the benign variant, so it must be excluded
    create(:gene, genome_accession: genome_accession, chromosome_accession: "NC_T1",
                  gene_id: 222, symbol: "BENGENE", start: 4000, stop: 6000,
                  orientation: "plus", gene_type: "PROTEIN_CODING")
    # BRCA1 — overlaps the significant chr17 DEL
    create(:gene, genome_accession: genome_accession, chromosome_accession: "NC_T17",
                  gene_id: 672, symbol: "BRCA1", start: 43_044_295, stop: 43_125_364,
                  orientation: "minus", gene_type: "PROTEIN_CODING")
  end

  after do
    FileUtils.rm_rf(upload_dir) if upload_dir.to_s.include?("data/uploads/")
  end

  def get_genes(params = {})
    get "/api/uploads/#{job.job_id}/variants/genes", params: params
    JSON.parse(response.body)
  end

  it "returns only genes hit by significant variants, deduped, sorted" do
    write_artifacts!
    body = get_genes
    expect(response).to have_http_status(:ok)
    symbols = body["genes"].map { |g| g["symbol"] }
    expect(symbols).to eq([ "SIGGENE", "BRCA1" ]) # chr1 before chr17, SIGGENE once (deduped)
    expect(body["count"]).to eq(2)

    sig = body["genes"].first
    expect(sig).to include("gene_id" => 111, "chrom" => "chr1",
                           "chromosome_accession" => "NC_T1", "start" => 1, "stop" => 1000,
                           "strand" => 1, "biotype" => "PROTEIN_CODING")
    expect(body["genes"].last["strand"]).to eq(-1) # BRCA1 is minus-strand
  end

  it "filters to the map's active variant type" do
    write_artifacts!
    body = get_genes(types: "SNP") # excludes the chr17 DEL → BRCA1 drops out
    expect(body["genes"].map { |g| g["symbol"] }).to eq([ "SIGGENE" ])
  end

  it "filters to a selected chromosome" do
    write_artifacts!
    body = get_genes(chrom: "chr17")
    expect(body["genes"].map { |g| g["symbol"] }).to eq([ "BRCA1" ])
  end

  it "404s when the manifest is missing" do
    FileUtils.mkdir_p(upload_dir)
    File.write(upload_dir.join("variants.table.json"), table_json.to_json)
    get "/api/uploads/#{job.job_id}/variants/genes"
    expect(response).to have_http_status(:not_found)
  end
end
