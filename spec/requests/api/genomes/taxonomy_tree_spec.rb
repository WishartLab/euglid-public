require "rails_helper"

RSpec.describe "GET /api/genomes/taxonomy/tree", type: :request do
  def tree
    get "/api/genomes/taxonomy/tree"
    expect(response).to have_http_status(:ok)
    JSON.parse(response.body)
  end

  def descendants(node)
    [ node ] + node.fetch("children", []).flat_map { |child| descendants(child) }
  end

  it "counts every live assembly once, distinguishes built references, and omits large data" do
    create(:genome, kingdom: "Fungi", species: "Shared species", status: "complete", cgview_json: { secret_large_field: "unused" })
    create(:genome, kingdom: "Fungi", species: "Shared species", status: "reference")
    create(:genome, kingdom: "Fungi", species: "Retired", status: "suppressed")

    root = tree
    expect(root.values_at("count", "built_count")).to eq([ 2, 1 ])
    species = descendants(root).find { |node| node["name"] == "Shared species" }
    expect(species.values_at("count", "built_count")).to eq([ 2, 1 ])
    expect(species["children"].map { |node| node.dig("genome", "status") }).to contain_exactly("complete", "reference")
    expect(response.body).not_to include("secret_large_field", "Retired", "cgview_json")
  end

  it "preserves gaps, missing kingdoms, unclassified references and partial lineages" do
    turtle = create(:genome, kingdom: "Metazoa", class_name: nil, order_name: "Testudines", species: "Chelonia mydas")
    protist = create(:genome, kingdom: nil, phylum: "Apicomplexa", species: "Babesia bovis")
    unknown = create(:genome, kingdom: nil, species: nil, genome_name: nil)
    partial = create(:genome, kingdom: "Metazoa", species: nil)

    root = tree
    nodes = descendants(root)
    expect(root["count"]).to eq(4)
    expect(nodes.filter_map { |node| node.dig("genome", "accession_number") }).to contain_exactly(
      turtle.accession_number, protist.accession_number, unknown.accession_number, partial.accession_number
    )
    expect(root["children"].map { |node| node["name"] }).to eq([ "Metazoa", "Protists", "Unclassified" ])
    protists, unclassified = root["children"].last(2)
    expect(protists["description"]).to start_with("Eukaryotes that are not animals, plants or fungi")
    expect(protists["description"]).to include("not a single evolutionary clade")
    expect(unclassified["description"]).to include("no taxonomy")
    expect(root["children"].first).not_to have_key("description")
    expect(nodes.find { |node| node["name"] == "Testudines" }["rank"]).to eq("order")
    expect(nodes.find { |node| node.dig("genome", "accession_number") == unknown.accession_number }["name"]).to eq(unknown.accession_number)
    expect(nodes.map { |node| node["id"] }.uniq.size).to eq(nodes.size)
    nodes.select { |node| node["children"] }.each do |node|
      expect(node["children"].sum { |child| child["count"] }).to eq(node["count"])
      expect(node["children"].sum { |child| child["built_count"] }).to eq(node["built_count"])
    end
  end

  it "does not merge same-named taxa in different lineages or truncate a species at 100 assemblies" do
    create_list(:genome, 101, kingdom: "Fungi", genus: "Shared name")
    create(:genome, kingdom: "Plantae", genus: "Shared name")
    nodes = descendants(tree)
    expect(nodes.select { |node| node["name"] == "Shared name" }.map { |node| node["count"] }).to contain_exactly(101, 1)
    expect(nodes.count { |node| node["genome"] }).to eq(102)
  end

  it "returns an empty catalogue and stable identifiers across requests" do
    expect(tree).to include("count" => 0, "built_count" => 0, "children" => [])
    create(:genome)
    expect(tree).to eq(tree)
  end
end
