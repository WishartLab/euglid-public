require "rails_helper"

RSpec.describe "GET /api/genomes", type: :request do
  it "makes genomes beyond the old 500-row cap reachable in stable order" do
    Genome.insert_all!(501.times.map do |i|
      { accession_number: "GCF_PAGE#{i.to_s.rjust(6, '0')}.1", species: "Same species", status: "complete" }
    end)
    create(:genome, status: "pending")

    get "/api/genomes", params: { per_page: 500 }
    first = response.parsed_body
    expect(first.slice("total", "page", "per_page", "next_page"))
      .to eq("total" => 501, "page" => 1, "per_page" => 500, "next_page" => 2)
    expect(first["genomes"].length).to eq(500)

    get "/api/genomes", params: { page: first["next_page"], per_page: 500 }
    last = response.parsed_body
    expect(last["genomes"].map { |g| g["accession_number"] }).to eq([ "GCF_PAGE000500.1" ])
    expect(last["next_page"]).to be_nil
    expect(first["genomes"].map { |g| g["accession_number"] } & last["genomes"].map { |g| g["accession_number"] }).to be_empty
  end

  it "returns an empty page with its total when past the end" do
    create(:genome)
    get "/api/genomes", params: { page: 2 }
    expect(response.parsed_body).to include("genomes" => [], "total" => 1, "next_page" => nil)
  end

  [ { page: 0 }, { page: "1.5" }, { page: "no" }, { page: 1_000_001 },
    { per_page: 0 }, { per_page: 501 }, { per_page: "2junk" } ].each do |pagination|
    it "rejects invalid pagination #{pagination}" do
      get "/api/genomes", params: pagination
      expect(response).to have_http_status(:bad_request)
    end
  end
end
