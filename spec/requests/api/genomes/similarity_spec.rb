require "rails_helper"

RSpec.describe "Indexed protein similarity", type: :request do
  let(:directory) { Dir.mktmpdir }
  let(:tsv) { File.join(directory, "similarity.tsv") }
  let(:genome) { create(:genome, similarity_tsv_path: tsv) }
  let(:path) { "/api/similarity/#{genome.accession_number}" }
  let(:manifest) { File.join(directory, "similarity", "manifest.json") }

  before do
    File.write(tsv, "query\ttarget\n")
    FileUtils.mkdir_p(File.dirname(manifest))
    File.write(manifest, {
      schema_version: 2, version: "a" * 32,
      source: { bytes: File.size(tsv), mtime_ns: (File.mtime(tsv).to_r * 1_000_000_000).to_i },
      counts: { unique_pairs: 0 }, contigs: [], pairs: []
    }.to_json)
  end
  after { FileUtils.remove_entry(directory) }

  it "serves the small precomputed overview with conditional caching" do
    get path
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body["schema_version"]).to eq(2)
    etag = response.headers["ETag"]
    get path, headers: { "If-None-Match" => etag }
    expect(response).to have_http_status(:not_modified)
  end

  it "never converts a TSV in the request path" do
    File.delete(manifest)
    get path
    expect(response).to have_http_status(:not_found)
    expect(response.parsed_body["code"]).to eq("not_prepared")
  end

  it "asks for a rebuild when the index predates the current schema" do
    File.write(manifest, JSON.parse(File.read(manifest)).merge("schema_version" => 1).to_json)
    get path
    expect(response).to have_http_status(:conflict)
    expect(response.parsed_body["code"]).to eq("rebuild_required")
  end

  it "rejects stale artifacts" do
    File.write(tsv, "changed source")
    get path
    expect(response).to have_http_status(:conflict)
  end

  it "passes only permitted query filters and the server-owned artifact path" do
    expect(BioServiceClient).to receive(:similarity_matches).with(genome,
      { "gene" => "BRCA1", "limit" => "100", "version" => "a" * 32, "closest" => "true" }).and_return({ "hits" => [], "total" => 0 })
    get "#{path}/matches", params: { gene: "BRCA1", limit: 100, version: "a" * 32, closest: true, tsv_path: "/etc/passwd" }
    expect(response).to have_http_status(:ok)
  end

  it "retrieves a single match with its generation" do
    expect(BioServiceClient).to receive(:similarity_matches).with(genome,
      { "version" => "a" * 32, hit_id: "12" }).and_return({ "hit" => { "id" => 12 } })
    get "#{path}/matches/12", params: { version: "a" * 32 }
    expect(response.parsed_body.dig("hit", "id")).to eq(12)
  end

  it "returns explicit service failures instead of empty successful pages" do
    allow(BioServiceClient).to receive(:similarity_matches).and_raise(BioServiceClient::Unavailable, "offline")
    get "#{path}/matches"
    expect(response).to have_http_status(:service_unavailable)
  end

  it "rejects unknown genomes" do
    get "/api/similarity/not-a-genome"
    expect(response).to have_http_status(:not_found)
  end
end
