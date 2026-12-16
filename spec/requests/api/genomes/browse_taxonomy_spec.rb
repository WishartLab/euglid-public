require "rails_helper"

RSpec.describe "GET /api/genomes/taxonomy/browse", type: :request do
  def browse(path = [])
    get "/api/genomes/taxonomy/browse", params: { path: path.to_json }
    JSON.parse(response.body)
  end

  it "auto-advances through single-option ranks and stops at the first branch" do
    create(:genome, kingdom: "Fungi", phylum: "Ascomycota", class_name: "Saccharomycetes")
    create(:genome, kingdom: "Fungi", phylum: "Ascomycota", class_name: "Eurotiomycetes")

    body = browse

    expect(response).to have_http_status(:ok)
    expect(body["level"]).to eq("class")
    expect(body["taxa"].map { |t| t["taxon"] }).to contain_exactly("Eurotiomycetes", "Saccharomycetes")
    # kingdom + phylum offered no choice, so they were collapsed and flagged auto;
    # class is the branch point and is NOT yet in the path.
    expect(body["path"]).to eq([
      { "level" => "kingdom", "value" => "Fungi", "auto" => true },
      { "level" => "phylum",  "value" => "Ascomycota", "auto" => true }
    ])
    expect(body["genomes"]).to eq([])
  end

  it "skips ranks that have no data at all (gaps in the lineage)" do
    create(:genome, kingdom: "Plantae", phylum: nil, class_name: "Bryopsida")
    create(:genome, kingdom: "Plantae", phylum: nil, class_name: "Magnoliopsida")

    body = browse

    expect(body["level"]).to eq("class")
    # phylum is blank for every genome, so it is skipped entirely (never appears in the path).
    expect(body["path"]).to eq([
      { "level" => "kingdom", "value" => "Plantae", "auto" => true }
    ])
    expect(body["taxa"].map { |t| t["taxon"] }).to contain_exactly("Bryopsida", "Magnoliopsida")
  end

  it "collapses all the way to the genome list when the lineage never branches" do
    create(:genome,
      accession_number: "GCF_LEAF_ONE.1",
      kingdom: "Animalia", phylum: "Chordata", class_name: "Mammalia",
      order_name: "Primates", family: "Hominidae", genus: "Homo", species: "Homo sapiens")

    body = browse

    expect(body["level"]).to be_nil
    expect(body["taxa"]).to eq([])
    expect(body["genomes"].map { |g| g["accession_number"] }).to eq([ "GCF_LEAF_ONE.1" ])
    expect(body["path"].last).to include("level" => "species", "value" => "Homo sapiens", "auto" => true)
  end

  it "reports per-option genome counts at a branch" do
    create(:genome, kingdom: "Fungi", phylum: "Ascomycota",    class_name: "Saccharomycetes")
    create(:genome, kingdom: "Fungi", phylum: "Ascomycota",    class_name: "Saccharomycetes")
    create(:genome, kingdom: "Fungi", phylum: "Basidiomycota", class_name: "Agaricomycetes")

    body = browse

    expect(body["level"]).to eq("phylum")
    counts = body["taxa"].to_h { |t| [ t["taxon"], t["count"] ] }
    expect(counts).to eq("Ascomycota" => 2, "Basidiomycota" => 1)
  end

  it "narrows to the chosen branch and keeps collapsing from there" do
    create(:genome,
      accession_number: "GCF_ASCO.1",
      kingdom: "Fungi", phylum: "Ascomycota", class_name: "Saccharomycetes",
      order_name: "Saccharomycetales", family: "Saccharomycetaceae",
      genus: "Saccharomyces", species: "Saccharomyces cerevisiae")
    create(:genome,
      accession_number: "GCF_BASIDIO.1",
      kingdom: "Fungi", phylum: "Basidiomycota", class_name: "Agaricomycetes",
      order_name: "Agaricales", family: "Tricholomataceae",
      genus: "Armillaria", species: "Armillaria mellea")

    # First branch is phylum; choosing Ascomycota should collapse straight to its lone genome.
    body = browse([ { level: "phylum", value: "Ascomycota" } ])

    expect(body["level"]).to be_nil
    expect(body["genomes"].map { |g| g["accession_number"] }).to eq([ "GCF_ASCO.1" ])
    expect(body["genomes"].first["status"]).to eq("complete")
  end

  it "leaves retired genomes out" do
    create(:genome, kingdom: "Fungi", phylum: "Ascomycota")
    create(:genome, kingdom: "Fungi", phylum: "Basidiomycota", status: "suppressed")
    create(:genome, kingdom: "Metazoa", phylum: "Chordata")

    body = browse

    expect(body["taxa"].to_h { |t| [ t["taxon"], t["count"] ] }).to eq("Fungi" => 1, "Metazoa" => 1)
    # Fungi now holds one live genome, so it collapses to the genome list.
    expect(browse([ { level: "kingdom", value: "Fungi" } ])["genomes"].size).to eq(1)
  end

  it "offers genomes without a kingdom under Protists, and walks into them" do
    create(:genome, kingdom: "Fungi", phylum: "Ascomycota")
    create(:genome, kingdom: nil, phylum: "Apicomplexa", species: "Babesia bovis")
    create(:genome, kingdom: "",  phylum: "Euglenozoa", species: "Leishmania major")

    body = browse

    expect(body["level"]).to eq("kingdom")
    expect(body["taxa"]).to eq([
      { "taxon" => "Fungi", "count" => 1 },
      { "taxon" => "", "count" => 2, "label" => "Protists" }
    ])

    body = browse([ { level: "kingdom", value: "" } ])

    expect(body["level"]).to eq("phylum")
    expect(body["taxa"].map { |t| t["taxon"] }).to eq(%w[Apicomplexa Euglenozoa])
    expect(body["path"]).to eq([ { "level" => "kingdom", "value" => "", "label" => "Protists" } ])
  end

  it "offers a genome without a rank by its next rank down" do
    create(:genome, kingdom: "Metazoa", phylum: "Chordata", class_name: "Aves", order_name: "Passeriformes")
    create(:genome, kingdom: "Metazoa", phylum: "Chordata", class_name: "Mammalia", order_name: "Primates")
    turtle = create(:genome, kingdom: "Metazoa", phylum: "Chordata", class_name: nil,
                             order_name: "Testudines", family: "Cheloniidae", species: "Chelonia mydas")

    body = browse

    # NCBI gives turtles no class, so Testudines is offered by its order.
    expect(body["level"]).to eq("class")
    expect(body["taxa"]).to eq([
      { "taxon" => "Aves", "count" => 1 },
      { "taxon" => "Mammalia", "count" => 1 },
      { "taxon" => "Testudines", "count" => 1, "level" => "order" }
    ])

    body = browse([ { level: "order", value: "Testudines" } ])

    expect(body["genomes"].map { |g| g["accession_number"] }).to eq([ turtle.accession_number ])
  end

  it "rejects a malformed path param" do
    get "/api/genomes/taxonomy/browse", params: { path: "not-json" }
    expect(response).to have_http_status(:bad_request)
  end

  it "names the organisms under a small option, so a genus can be told by its common name" do
    create(:genome, kingdom: "Viridiplantae", genus: "Lathyrus", common_name: "garden pea")
    create(:genome, kingdom: "Viridiplantae", genus: "Cicer", common_name: "chickpea")
    6.times { |i| create(:genome, kingdom: "Viridiplantae", genus: "Vigna", common_name: "bean #{i}") }

    taxa = browse([ { level: "kingdom", value: "Viridiplantae" } ])["taxa"].index_by { |t| t["taxon"] }

    expect(taxa["Lathyrus"]["common_names"]).to eq([ "garden pea" ])
    expect(taxa["Cicer"]["common_names"]).to eq([ "chickpea" ])
    expect(taxa["Vigna"]).not_to have_key("common_names") # six genomes: too many to name a few
  end
end

