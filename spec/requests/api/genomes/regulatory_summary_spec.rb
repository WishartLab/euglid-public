require "rails_helper"

RSpec.describe "GET /api/genomes/:accession/regulatory_summary", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_REG_SUM.1") }
  let(:gene) { ->(symbol, chr, start) { create(:gene, genome: genome, symbol: symbol, gene_id: symbol.sum, chromosome_accession: chr, start: start, stop: start + 100) } }

  before do
    create(:chromosome, genome: genome, chr_accession: "chrA", sequence_length: 3_000_000)
    create(:chromosome, genome: genome, chr_accession: "chrB", sequence_length: 1_000_000)
    hub, other = gene.call("HUB", "chrA", 100), gene.call("TF2", "chrA", 2_500_000)
    t1, t2, t3 = gene.call("T1", "chrA", 1_200_000), gene.call("T2", "chrB", 300), gene.call("T3", "chrB", 900_000)
    link = ->(s, t, attrs) { create(:gene_interaction, { genome: genome, source_gene: s, target_gene: t, source_record_id: SecureRandom.hex(3) }.merge(attrs)) }
    link.call(hub, t1, confidence: "high", interaction_type: "activates", source_db: "trrust")
    link.call(hub, t2, confidence: "low", interaction_type: "binds", source_db: "tflink_ls")
    link.call(hub, t3, confidence: "low", interaction_type: "binds", source_db: "tflink_ls")
    link.call(other, t2, confidence: "medium", interaction_type: "represses", source_db: "trrust")
  end

  def summary(params = {})
    get "/api/genomes/#{genome.accession_number}/regulatory_summary", params: params
    JSON.parse(response.body)
  end

  it "counts every link per chromosome pair and per bin, with the busiest regulators" do
    body = summary
    expect(response).to have_http_status(:ok)
    expect(body["total"]).to eq(4)
    expect(body["bin_size"]).to eq(10_000) # 4 Mb in at most 400 stretches
    expect(body["pairs"].map { |p| [ p["source"], p["target"], p["links"], p["curated"], p["activates"], p["represses"], p["signed"] ] })
      .to eq([ [ "chrA", "chrB", 3, 1, 0, 1, 1 ], [ "chrA", "chrA", 1, 1, 1, 0, 1 ] ])
    a_b = body["pairs"].first
    expect(a_b["target_position"]).to eq((300 + 900_000 + 300) / 3)
    first_bin = body["bins"].find { |b| b["chromosome"] == "chrA" && b["start"] == 1 }
    expect(first_bin).to include("regulators" => 3, "targets" => 0)
    expect(body["hubs"].map { |h| [ h["gene"]["symbol"], h["targets"] ] }).to eq([ [ "HUB", 3 ], [ "TF2", 1 ] ])
  end

  it "applies the explorer's filters" do
    body = summary(confidence: "high,medium")
    expect(body["total"]).to eq(2)
    expect(summary(interaction_type: "represses")["hubs"].map { |h| h["gene"]["symbol"] }).to eq(%w[TF2])
    summary(confidence: "bogus")
    expect(response).to have_http_status(:bad_request)
  end

  it "lists one ribbon's records through the explorer's chromosome-pair filter" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions",
        params: { source_chromosome: "chrA", target_chromosome: "chrB", confidence: "high,medium,low,inferred" }
    expect(JSON.parse(response.body)["total"]).to eq(3)
  end
end
