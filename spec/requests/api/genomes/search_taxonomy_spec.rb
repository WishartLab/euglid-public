require "rails_helper"

RSpec.describe "Genome search", type: :request do
  before do
    create(:genome, species: "Lathyrus oleraceus", genome_name: "Lathyrus oleraceus", common_name: "garden pea",
                    other_names: "Pisum sativum\npea")
    create(:genome, species: "Prunus persica", genome_name: "Prunus persica", common_name: "peach")
  end

  it "ranks matches and says which names each result goes by" do
    get "/api/genomes/taxonomy/search", params: { query: "pea" }

    results = JSON.parse(response.body)["results"]
    expect(results.map { |r| r["genome_name"] }).to eq([ "garden pea", "peach" ])
    expect(results.first).to include("common_name" => "garden pea", "scientific_name" => "Lathyrus oleraceus",
                                      "other_names" => [ "Pisum sativum", "pea" ], "status" => "complete")
  end

  it "carries the species card's picture and a short lead, without the image bytes" do
    SpeciesProfile.create!(species: "Lathyrus oleraceus", status: "found", fetched_at: Time.current,
                           article_title: "Pea", article_url: "https://en.wikipedia.org/wiki/Pea",
                           extract: "The pea is most commonly the small spherical seed. " * 10,
                           image_sha256: "a" * 64, image_data: "PNG", image_content_type: "image/png",
                           image_author: "Ann", image_licence: "CC BY 4.0")
    SpeciesProfile.create!(species: "Prunus persica", status: "not_found", fetched_at: Time.current)
    get "/api/genomes/taxonomy/search", params: { query: "pea" }

    pea, peach = JSON.parse(response.body)["results"]
    card = pea["card"]
    expect(card["extract"]).to start_with("The pea is most commonly").and end_with("...")
    expect(card["extract"].length).to be <= SpeciesProfile::SUMMARY_LENGTH
    expect(card["article"]).to eq("title" => "Pea", "licence" => "CC BY-SA 4.0")
    expect(card["image"]).to include("author" => "Ann", "licence" => "CC BY 4.0")
    expect(card["image"]["url"]).to match(%r{\A/api/species_cards/\d+/image\?v=a{12}\z})
    expect(peach).not_to have_key("card")
    expect(response.body).not_to include("PNG")
  end

  it "finds a genome under a former name" do
    get "/api/genomes/taxonomy/search", params: { query: "Pisum sativum" }

    expect(JSON.parse(response.body)["results"].map { |r| r["genome_name"] }).to eq([ "garden pea" ])
  end

  it "returns nothing for a query under two characters" do
    get "/api/genomes/taxonomy/search", params: { query: "p" }

    expect(JSON.parse(response.body)).to eq("results" => [])
  end

  it "answers autocomplete under q= and query= alike" do
    get "/api/genomes/autocomplete", params: { q: "garden" }
    by_q = JSON.parse(response.body)
    get "/api/genomes/autocomplete", params: { query: "garden" }

    expect(JSON.parse(response.body)).to eq(by_q)
    expect(by_q.map { |r| r["species"] }).to eq([ "Lathyrus oleraceus" ])
  end
end
