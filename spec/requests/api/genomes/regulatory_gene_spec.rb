require "rails_helper"

RSpec.describe "GET /api/genomes/:accession/regulatory_gene", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_REG_GENE.1") }
  let(:tp53) { create(:gene, genome: genome, symbol: "TP53", gene_id: 7157, chromosome_accession: "chr17", start: 100, stop: 200) }
  let(:cdkn1a) { create(:gene, genome: genome, symbol: "CDKN1A", gene_id: 1026, chromosome_accession: "chr6", start: 500, stop: 600) }
  let(:mdm2) { create(:gene, genome: genome, symbol: "MDM2", gene_id: 4193, chromosome_accession: "chr12", start: 300, stop: 400) }
  let(:bax) { create(:gene, genome: genome, symbol: "BAX", gene_id: 581, chromosome_accession: "chr19", start: 700, stop: 800) }

  def link(source, target, attrs)
    create(:gene_interaction, { genome: genome, source_gene: source, target_gene: target,
                                source_record_id: SecureRandom.hex(4) }.merge(attrs))
  end

  before do
    %w[chr17 chr6 chr12 chr19].each { |chr| create(:chromosome, genome: genome, chr_accession: chr, sequence_length: 10_000) }
    link(tp53, cdkn1a, source_db: "trrust", confidence: "high", interaction_type: "activates", pubmed_ids: %w[1 2])
    link(tp53, cdkn1a, source_db: "tflink", confidence: "medium", interaction_type: "binds", pubmed_ids: %w[2 3])
    link(tp53, bax, source_db: "tflink_ls", confidence: "low", interaction_type: "binds", pubmed_ids: %w[9])
    link(tp53, mdm2, source_db: "trrust", confidence: "medium", interaction_type: "activates", pubmed_ids: %w[4])
    link(tp53, mdm2, source_db: "collectri", confidence: "medium", interaction_type: "represses", pubmed_ids: %w[5])
    link(mdm2, tp53, source_db: "go", confidence: "medium", interaction_type: "represses", pubmed_ids: %w[6])
  end

  def fetch(gene, extra = {})
    get "/api/genomes/#{genome.accession_number}/regulatory_gene", params: { gene: gene }.merge(extra)
    JSON.parse(response.body)
  end

  it "combines each partner's records across sources, ranked curated first" do
    body = fetch("tp53")
    expect(response).to have_http_status(:ok)
    expect(body["gene"]).to include("symbol" => "TP53", "ncbi_id" => 7157, "chromosome" => "chr17")
    targets = body["targets"]
    expect(targets.map { |p| p["partner"]["symbol"] }).to eq(%w[CDKN1A MDM2 BAX])
    expect(targets.first).to include("effect" => "activates", "mixed" => false, "tier" => "high",
                                     "sources" => %w[tflink trrust], "publications" => 3, "records" => 2)
    expect(targets.second).to include("effect" => "binds", "mixed" => true)
    expect(targets.third).to include("tier" => "low", "sources" => %w[tflink_ls])
  end

  it "lists regulators separately and counts both directions by effect and tier" do
    body = fetch("7157")
    expect(body["regulators"].map { |p| [ p["partner"]["symbol"], p["effect"], p["role"] ] }).to eq([ %w[MDM2 represses regulator] ])
    expect(body["counts"]["targets"]).to eq("total" => 3, "effects" => { "activates" => 1, "binds" => 2 },
                                            "tiers" => { "high" => 1, "medium" => 1, "low" => 1 })
    expect(body["counts"]["regulators"]["total"]).to eq(1)
  end

  it "caps each list but counts every partner" do
    body = fetch("TP53", limit: 1)
    expect(body["targets"].size).to eq(1)
    expect(body["counts"]["targets"]["total"]).to eq(3)
  end

  it "says plainly when the gene is not on the map, and rejects a missing gene" do
    fetch("NOPE")
    expect(response).to have_http_status(:not_found)
    expect(JSON.parse(response.body)["error"]).to include("NOPE")
    fetch("")
    expect(response).to have_http_status(:bad_request)
  end

  it "describes the gene as a factor: its motifs, its binding sites and those near it, and partners' families" do
    RegulatoryMotif.create!(genome: genome, ncbi_gene_id: 7157, matrix_id: "MA0106.3", name: "TP53", tf_class: "p53 domain factors",
                            tf_family: "p53-related factors", matrix_taxon_ids: [ 9606 ], matched_by: "species", pfm: { "A" => [ 1.0 ] })
    RegulatoryMotif.create!(genome: genome, ncbi_gene_id: 4193, matrix_id: "MA9999.1", name: "MDM2", tf_family: "Ubiquitin ligases",
                            matched_by: "taxon group", pfm: { "A" => [ 1.0 ] })
    site = ->(ncbi, chr, start) { RegulatoryBindingSite.create!(genome: genome, ncbi_gene_id: ncbi, chromosome_accession: chr, start: start, stop: start + 10, source_db: "tflink", method: "ORegAnno") }
    site.call(7157, "chr6", 450)      # TP53's own site, near CDKN1A
    site.call(4193, "chr17", 150)     # MDM2 (a regulator of TP53) binds near TP53
    site.call(581, "chr17", 90_000)   # too far from TP53

    body = fetch("TP53")
    expect(body["factor"]).to include("family" => "p53-related factors", "binding_sites" => 1)
    expect(body["factor"]["motifs"].first).to include("matrix_id" => "MA0106.3", "matched_by" => "species", "pfm" => { "A" => [ 1.0 ] })
    expect(body["regulators"].first["partner"]["family"]).to eq("Ubiquitin ligases")
    expect(body["binding_sites"]["own"].map { |s| [ s["factor"], s["chromosome"], s["start"] ] }).to eq([ [ "TP53", "chr6", 450 ] ])
    expect(body["binding_sites"]["near"].map { |s| [ s["factor"], s["regulator"] ] }).to eq([ [ "MDM2", true ] ])
  end

  it "takes a family from CIS-BP where JASPAR has none, and orders JASPAR's motifs before CIS-BP's" do
    RegulatoryFactorFamily.create!(genome: genome, ncbi_gene_id: 7157, name: "TP53", family: "p53", motif_status: "direct",
                                   source_id: "T1", source_db: "cisbp")
    RegulatoryFactorFamily.create!(genome: genome, ncbi_gene_id: 4193, name: "MDM2", family: "Unknown", motif_status: "none",
                                   source_id: "T2", source_db: "cisbp")
    RegulatoryMotif.create!(genome: genome, ncbi_gene_id: 7157, matrix_id: "M00001_3.10", name: "TP53", tf_family: "p53",
                            matched_by: "CIS-BP direct", pfm: { "A" => [ 0.5 ] })
    factor = fetch("TP53")["factor"]
    expect(factor).to include("family" => "p53", "family_source" => "CIS-BP")
    expect(fetch("TP53")["regulators"].first["partner"]["family"]).to eq("Unknown")

    RegulatoryMotif.create!(genome: genome, ncbi_gene_id: 7157, matrix_id: "MA0106.3", name: "TP53", tf_family: "p53-related factors",
                            matched_by: "taxon group", pfm: { "A" => [ 1.0 ] })
    factor = fetch("TP53")["factor"]
    expect(factor["motifs"].map { |m| m["matrix_id"] }).to eq(%w[MA0106.3 M00001_3.10])
    expect(factor).to include("family" => "p53-related factors", "family_source" => "JASPAR")
  end

  it "gives the network of the gene and its best partners, including links among the partners" do
    link(mdm2, cdkn1a, source_db: "trrust", confidence: "medium", interaction_type: "represses", pubmed_ids: %w[7])
    network = fetch("TP53")["network"]
    expect(network["nodes"]).to contain_exactly(tp53.id, cdkn1a.id, mdm2.id, bax.id)
    edges = network["edges"].to_h { |e| [ [ e["source"], e["target"] ], e.slice("effect", "mixed", "tier", "sources") ] }
    expect(edges[[ mdm2.id, cdkn1a.id ]]).to eq("effect" => "represses", "mixed" => false, "tier" => "medium", "sources" => %w[trrust])
    expect(edges[[ tp53.id, mdm2.id ]]).to include("effect" => "binds", "mixed" => true, "sources" => %w[collectri trrust])
    expect(edges[[ mdm2.id, tp53.id ]]).to include("effect" => "represses")
    expect(edges.size).to eq(5)
  end

  it "lists the GO processes the gene's targets share, strongest first" do
    [ [ "GO:0006974", "DNA damage response", 1e-6 ], [ "GO:0006915", "apoptotic process", 1e-9 ] ].each do |go, name, p|
      RegulatoryGoTerm.create!(genome: genome, ncbi_gene_id: 7157, go_id: go, name: name, targets_with_term: 30, targets_tested: 90,
                               genes_with_term: 400, genes_tested: 18_000, fold: 15.0, p_adjusted: p)
    end
    expect(fetch("TP53")["go_terms"].map { |t| [ t["go_id"], t["targets_with_term"] ] })
      .to eq([ [ "GO:0006915", 30 ], [ "GO:0006974", 30 ] ])
  end

  it "lists one pair's source records through the explorer's partner filter" do
    get "/api/genomes/#{genome.accession_number}/regulatory_interactions",
        params: { gene: "TP53", partner: mdm2.id, confidence: "high,medium,low,inferred" }
    records = JSON.parse(response.body)["interactions"]
    expect(records.map { |r| r["source_db"] }).to contain_exactly("trrust", "collectri", "go")
  end
end
