require "rails_helper"

# The FASTA matcher pages through `references`. The legacy `nearest_actg`
# endpoint remains available but no longer selects FASTA candidates.
RSpec.describe "Api::Internal::Genomes", type: :request do
  let(:secret) { "test-secret" }

  before do
    allow(ENV).to receive(:fetch).and_call_original
    allow(ENV).to receive(:fetch).with("BIO_SERVICE_SECRET", nil).and_return(secret)
  end

  def auth_headers
    { "X-Bio-Service-Secret" => secret }
  end

  def json
    JSON.parse(response.body)
  end

  # A complete genome with an evenly-split A/C/T/G composition summing to
  # `length`, stored the way the pipeline stores it (sequence_length is varchar).
  def complete_genome(length:, **attrs)
    quarter = length / 4
    create(:genome,
           status:          "complete",
           sequence_length: length.to_s,
           adenine_count:   quarter,
           cytosine_count:  quarter,
           thymine_count:   quarter,
           guanine_count:   quarter,
           **attrs)
  end

  def query_for(length)
    quarter = length / 4
    { sequence_length: length,
      adenine_count:  quarter, cytosine_count: quarter,
      thymine_count:  quarter, guanine_count:  quarter }
  end

  describe "POST /api/internal/genomes/nearest_actg" do
    it "returns a reference whose length + composition are within +/-10%" do
      g = complete_genome(length: 12_000_000)

      post "/api/internal/genomes/nearest_actg",
           params: query_for(12_000_000), headers: auth_headers, as: :json

      expect(response).to have_http_status(:ok)
      expect(json["accessions"]).to include(g.accession_number)
    end

    # Regression: sequence_length is a varchar column. The old code compared it
    # as a *string* range, which wrongly excluded a 9.9 Mbp reference for a
    # 10.5 Mbp query ("9900000" > "11550000.0" lexicographically). The numeric
    # cast includes it.
    it "includes a 9.9 Mbp reference for a 10.5 Mbp query (numeric, not lexicographic)" do
      g = complete_genome(length: 9_900_000)

      post "/api/internal/genomes/nearest_actg",
           params: query_for(10_500_000), headers: auth_headers, as: :json

      expect(response).to have_http_status(:ok)
      expect(json["accessions"]).to include(g.accession_number)
    end

    it "excludes references outside the +/-10% length window" do
      far = complete_genome(length: 20_000_000)

      post "/api/internal/genomes/nearest_actg",
           params: query_for(10_500_000), headers: auth_headers, as: :json

      expect(json["accessions"]).not_to include(far.accession_number)
    end

    it "excludes non-complete genomes" do
      wip = complete_genome(length: 12_000_000, status: "processing")

      post "/api/internal/genomes/nearest_actg",
           params: query_for(12_000_000), headers: auth_headers, as: :json

      expect(json["accessions"]).not_to include(wip.accession_number)
    end

    it "returns [] for a zero-length query" do
      complete_genome(length: 12_000_000)

      post "/api/internal/genomes/nearest_actg",
           params: { sequence_length: 0 }, headers: auth_headers, as: :json

      expect(json["accessions"]).to eq([])
    end

    it "rejects requests without the shared secret" do
      post "/api/internal/genomes/nearest_actg", params: query_for(12_000_000), as: :json
      expect(response).to have_http_status(:unauthorized)
    end
  end

  describe "GET /api/internal/genomes/references" do
    it "returns only complete genomes that have a signature path" do
      with_sig = complete_genome(
        length: 12_000_000,
        sourmash_signature_path: "data/genomes/fungi/x/genome.sig"
      )
      without_sig = complete_genome(length: 12_000_000, sourmash_signature_path: nil)
      complete_genome(length: 12_000_000, sourmash_signature_path: "")
      complete_genome(length: 12_000_000, status: "processing", sourmash_signature_path: "pending.sig")

      get "/api/internal/genomes/references", headers: auth_headers

      accs = json["genomes"].map { |h| h["accession_number"] }
      expect(accs).to eq([ with_sig.accession_number ])
      expect(accs).not_to include(without_sig.accession_number)
      expect(json).to include("total" => 1, "next_after_id" => nil, "through_id" => with_sig.id)
    end

    it "gives each reference's proteome sketch for the protein tier" do
      genome = complete_genome(length: 12_000_000, sourmash_signature_path: "data/genomes/fungi/x/genome.sig",
                               proteome_signature_path: "data/genomes/fungi/x/proteome.sig",
                               species: "Saccharomyces cerevisiae", genus: "Saccharomyces",
                               family: "Saccharomycetaceae", order_name: "Saccharomycetales",
                               class_name: "Saccharomycetes", phylum: "Ascomycota", kingdom: "Fungi")
      complete_genome(length: 12_000_000, sourmash_signature_path: "data/genomes/fungi/y/genome.sig")

      get "/api/internal/genomes/references", headers: auth_headers

      expect(json["genomes"].map { |h| h["proteome_signature_path"] }).to eq([ "data/genomes/fungi/x/proteome.sig", nil ])
      expect(json["genomes"].first["accession_number"]).to eq(genome.accession_number)
      expect(json["genomes"].first["lineage"]).to eq(
        "species" => "Saccharomyces cerevisiae", "genus" => "Saccharomyces", "family" => "Saccharomycetaceae",
        "order" => "Saccharomycetales", "class" => "Saccharomycetes", "phylum" => "Ascomycota", "kingdom" => "Fungi")
    end

    it "enumerates beyond 500 references in ID order with metadata" do
      genomes = Array.new(503) do |i|
        { accession_number: "GCF_PAGE#{i}.1", status: "complete",
          sequence_length: (12_000_000 + i).to_s, genome_name: "Reference #{i}",
          common_name: "Example #{i}", sourmash_signature_path: "data/ref#{i}.sig" }
      end
      Genome.insert_all!(genomes)
      get "/api/internal/genomes/references", headers: auth_headers
      expect(response).to have_http_status(:ok)
      first = json
      expect(first["genomes"].size).to eq(500)
      expect(first["total"]).to eq(503)
      expect(first["genomes"].first).to include(
        "accession_number" => "GCF_PAGE0.1", "genome_name" => "Reference 0",
        "common_name" => "Example 0", "sequence_length" => "12000000"
      )

      # A new reference cannot extend this scan; it is included by the next one.
      complete_genome(length: 24_000_000, sourmash_signature_path: "new.sig")
      get "/api/internal/genomes/references", headers: auth_headers,
          params: { after_id: first["next_after_id"], through_id: first["through_id"] }
      expect(response).to have_http_status(:ok)
      expect(json).to include("total" => 503, "next_after_id" => nil, "through_id" => first["through_id"])
      expect((first["genomes"] + json["genomes"]).map { |g| g["accession_number"] }).to eq(genomes.map { |g| g[:accession_number] })
    end

    it "returns an explicit empty final page for an empty catalogue" do
      get "/api/internal/genomes/references", headers: auth_headers
      expect(json).to eq("genomes" => [], "total" => 0, "through_id" => 0, "next_after_id" => nil)
    end

    [ { after_id: -1 }, { after_id: "oops" }, { per_page: 501 },
      { per_page: 0 }, { after_id: 5, through_id: 4 } ].each do |params|
      it "rejects invalid pagination #{params}" do
        get "/api/internal/genomes/references", params: params, headers: auth_headers
        expect(response).to have_http_status(:bad_request)
      end
    end

    it "requires the shared secret" do
      get "/api/internal/genomes/references"
      expect(response).to have_http_status(:unauthorized)
    end
  end
end
