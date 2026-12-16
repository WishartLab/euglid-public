require "rails_helper"

RSpec.describe "GET /api/genomes/:accession/regulatory_interactions", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_REG_TEST.1") }
  let(:src)    { create(:gene, genome: genome, symbol: "TP53", chromosome_accession: "chr17", start: 100, stop: 200) }
  let(:tgt)    { create(:gene, genome: genome, symbol: "CDKN1A", chromosome_accession: "chr6", start: 5000, stop: 6000) }

  # Use distinct gene pairs per row so the (source, target, source_db) unique
  # index doesn't reject duplicate edges. Three pairs cover the three
  # (confidence, type, source_db) combinations the filter tests rely on.
  let(:tgt2) { create(:gene, genome: genome, symbol: "BAX",  chromosome_accession: "chr19", start: 1000, stop: 2000) }
  let(:tgt3) { create(:gene, genome: genome, symbol: "MDM2", chromosome_accession: "chr12", start: 3000, stop: 4000) }

  before do
    %w[chr17 chr6 chr19 chr12].each do |chr|
      create(:chromosome, genome: genome, chr_accession: chr, sequence_length: 10_000)
    end
    create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt,
                              confidence: "high", interaction_type: "activates",
                              source_db: "trrust", source_record_id: "high1")
    create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt2,
                              confidence: "medium", interaction_type: "represses",
                              source_db: "trrust", source_record_id: "med1")
    create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt3,
                              confidence: "low",    interaction_type: "binds",
                              source_db: "tflink", source_record_id: "low1")
  end

  it "returns only high-confidence rows by default" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions"
    body = JSON.parse(response.body)
    expect(response).to have_http_status(:ok)
    expect(body["total"]).to eq(1)
    expect(body["interactions"].first["confidence"]).to eq("high")
  end

  it "filters by interaction_type" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions",
        params: { confidence: "high,medium,low", interaction_type: "represses" }
    body = JSON.parse(response.body)
    expect(body["total"]).to eq(1)
    expect(body["interactions"].first["type"]).to eq("represses")
  end

  it "returns inferred co-expression links only when the inferred tier is requested" do
    create(:gene_interaction, genome: genome, source_gene: src, target_gene: tgt,
                              confidence: "inferred", interaction_type: "binds", source_db: "pea_atlas",
                              source_record_id: "Psat1g1|Psat2g2", pubmed_ids: [])

    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { confidence: "high,medium" }
    expect(JSON.parse(response.body)["interactions"].map { |i| i["confidence"] }).not_to include("inferred")

    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { confidence: "high,medium,inferred" }
    body = JSON.parse(response.body)
    expect(body["total"]).to eq(3)
    inferred = body["interactions"].find { |i| i["confidence"] == "inferred" }
    expect(inferred).to include("source_db" => "pea_atlas", "type" => "binds", "pubmed_ids" => [])
    expect(body["dataset"]["source_counts"]).to include("pea_atlas" => 1)
  end

  it "lists TFLink high-throughput binding after every curated link, as an unspecified effect" do
    binding = create(:gene_interaction, genome: genome, source_gene: tgt2, target_gene: tgt,
                                        confidence: "low", interaction_type: "activates", source_db: "tflink_ls",
                                        source_record_id: "ls1", pubmed_ids: %w[1 2 3 4])

    get "/api/genomes/#{genome.accession_number}/regulatory_interactions",
        params: { confidence: "high,medium,low,inferred" }
    body = JSON.parse(response.body)
    expect(body["interactions"].map { |i| i["confidence"] }).to eq(%w[high medium low low])
    row = body["interactions"].find { |i| i["id"] == binding.id }
    expect(row).to include("source_db" => "tflink_ls", "type" => "binds")
    expect(body["dataset"]["source_counts"]).to include("tflink_ls" => 1)

    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { confidence: "low", source_db: "tflink_ls" }
    expect(JSON.parse(response.body)["interactions"].map { |i| i["id"] }).to eq([ binding.id ])
  end

  it "lists curated links first, then inferred ones, then binding only" do
    inferred = create(:gene_interaction, genome: genome, source_gene: tgt3, target_gene: tgt2, confidence: "inferred",
                                         interaction_type: "activates", source_db: "collectri_ortholog",
                                         source_record_id: "orth1", pubmed_ids: %w[1 2 3 4 5])
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { confidence: "high,medium,low,inferred" }
    body = JSON.parse(response.body)
    expect(body["interactions"].map { |i| i["confidence"] }).to eq(%w[high medium inferred low])
    expect(body["interactions"].find { |i| i["id"] == inferred.id }).to include("type" => "activates")
  end

  it "filters by source_db" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions",
        params: { confidence: "high,medium,low", source_db: "tflink" }
    body = JSON.parse(response.body)
    types = body["interactions"].map { |i| i["source_db"] }.uniq
    expect(types).to eq([ "tflink" ])
  end

  it "clamps limit to the configured ceiling" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions",
        params: { confidence: "high,medium,low", limit: 999_999 }
    body = JSON.parse(response.body)
    expect(body["filters"]["limit"]).to eq(500)
  end

  it "serializes both endpoints with chromosome + position + ncbi_id" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions"
    row = JSON.parse(response.body)["interactions"].first
    expect(row["source"]).to include("symbol" => "TP53", "chromosome" => "chr17", "start" => 100)
    expect(row["target"]).to include("symbol" => "CDKN1A", "chromosome" => "chr6", "stop" => 6000)
    expect(row["source"]).to have_key("ncbi_id")
    expect(row["target"]).to have_key("ncbi_id")
  end

  it "includes the genome's organism in the payload" do
    genome.update!(organism_id: 559292, species: "Saccharomyces cerevisiae", common_name: "baker's yeast")
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions"
    body = JSON.parse(response.body)
    expect(body["organism"]).to include(
      "id"      => 559292,
      "species" => "Saccharomyces cerevisiae",
      "common_name" => "baker's yeast"
    )
  end

  it "404s an unknown accession" do
    get "/api/genomes/does-not-exist/regulatory_interactions"
    expect(response).to have_http_status(:not_found)
  end
  it "counts all matches before paging and returns stable disjoint pages" do
    params = { confidence: "high,medium,low", limit: 1 }
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: params
    first = JSON.parse(response.body)
    expect(first).to include("total" => 3, "returned" => 1, "has_more" => true)
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: params.merge(offset: 1)
    second = JSON.parse(response.body)
    expect(second["interactions"].first["id"]).not_to eq(first["interactions"].first["id"])
  end

  it "queries exact genes and incoming/outgoing direction before paging" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { gene: "cdkn1a", direction: "incoming" }
    expect(JSON.parse(response.body)["total"]).to eq(1)
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { gene: "CDKN1A", direction: "outgoing" }
    expect(JSON.parse(response.body)["total"]).to eq(0)
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { gene: "TP5" }
    expect(JSON.parse(response.body)["total"]).to eq(0)
  end

  it "filters either chromosome endpoint and publication count" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { chromosome: "chr6" }
    expect(JSON.parse(response.body)["total"]).to eq(1)
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { min_publications: 100 }
    expect(JSON.parse(response.body)["total"]).to eq(0)
  end

  it "excludes unavailable map loci explicitly" do
    tgt.update!(chromosome_accession: "unplaced")
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions"
    body = JSON.parse(response.body)
    expect(body["total"]).to eq(0)
    expect(body.dig("dataset", "excluded_count")).to eq(1)
  end

  it "does not infer a signed effect from TFLink methods or conflicting TRRUST modes" do
    edge = GeneInteraction.find_by(source_gene: src, target_gene: tgt)
    edge.update!(evidence: "TRRUST mode=Activation / TRRUST mode=Repression")
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions"
    expect(JSON.parse(response.body)["interactions"].first["type"]).to eq("binds")
    edge.update!(source_db: "tflink", evidence: "activation assay")
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { interaction_type: "activates" }
    expect(JSON.parse(response.body)["total"]).to eq(0)
  end

  it "rejects malformed filters" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { direction: "invalid" }
    expect(response).to have_http_status(:bad_request)
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions", params: { offset: "nope" }
    expect(response).to have_http_status(:bad_request)
  end
end
