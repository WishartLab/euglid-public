require "rails_helper"
require "zlib"
require "stringio"

RSpec.describe "GET /api/genome", type: :request do
  let(:cgview) do
    { "cgview" => { "sequence" => { "contigs" => [
      { "id" => "NC_001133.9", "name" => "NC_001133.9", "length" => 230_218 },
      { "id" => "NC_001224.1", "name" => "NC_001224.1", "length" => 85_779 }
    ] }, "features" => [] } }
  end
  let!(:genome) do
    create(:genome, accession_number: "GCF_000146045.2", cgview_json: cgview, chromosome_count: 16,
                    assembly_stats: { "scaffold_n50" => 924_431 }, assembly_info: { "assembly_name" => "R64" },
                    annotation_info: { "provider" => "SGD" }, annotation_release: "SGD R64-5-1")
  end
  let!(:chr_i)  { create(:chromosome, genome: genome, chr_accession: "NC_001133.9", name: "I", ucsc_name: "chrI",
                                      genbank_accession: "BK006935.2",
                                      molecule_type: "Chromosome", role: "assembled-molecule",
                                      assembly_unit: "Primary Assembly", sequence_length: 230_218) }
  let!(:chr_mt) { create(:chromosome, genome: genome, chr_accession: "NC_001224.1", name: "MT", ucsc_name: "chrM",
                                      genbank_accession: "KP263414.1",
                                      molecule_type: "Mitochondrion", role: "assembled-molecule",
                                      assembly_unit: "non-nuclear", sequence_length: 85_779) }

  def fetch(accession = "GCF_000146045.2")
    get "/api/genome", params: { accession: accession }
    JSON.parse(response.body)
  end

  it "lists every persisted contig keyed by accession with its display name and molecule type" do
    body = fetch
    expect(response).to have_http_status(:ok)
    expect(body["contigs"]).to eq([
      { "id" => "NC_001133.9", "name" => "I",  "ucsc_name" => "chrI", "genbank_accession" => "BK006935.2",
        "molecule_type" => "Chromosome", "role" => "assembled-molecule", "assembly_unit" => "Primary Assembly",
        "length" => 230_218 },
      { "id" => "NC_001224.1", "name" => "MT", "ucsc_name" => "chrM", "genbank_accession" => "KP263414.1",
        "molecule_type" => "Mitochondrion", "role" => "assembled-molecule", "assembly_unit" => "non-nuclear",
        "length" => 85_779 }
    ])
    expect(body["assembly_stats"]).to eq("scaffold_n50" => 924_431)
    expect(body["assembly_info"]).to eq("assembly_name" => "R64")
    expect(body["annotation_info"]).to eq("provider" => "SGD")
    expect(body["annotation_release"]).to eq("SGD R64-5-1")
    expect(JSON.parse(body["cgview_json"])["cgview"]["sequence"]["contigs"].size).to eq(2)
    # Not refreshed yet: no coverage to show.
    expect(body["annotation_coverage"]).to be_nil
  end

  it "says whether the genome has regulatory edges to show" do
    expect(fetch["has_regulation"]).to be(false)
    create(:gene_interaction, genome: create(:genome))
    expect(fetch["has_regulation"]).to be(false)
    create(:gene_interaction, genome: genome)
    expect(fetch["has_regulation"]).to be(true)
  end

  it "serves the local karyotype only for the requested assembly" do
    Dir.mktmpdir do |dir|
      allow(ENV).to receive(:[]).and_call_original
      allow(ENV).to receive(:[]).with("DATA_DIR").and_return(dir)
      expect(fetch["karyotype"]).to be_nil
      ReferenceKaryotype.new.write(assembly: genome.accession_number, database: "example",
        chromosomes: { chr_i.chr_accession => { name: "I", length: chr_i.sequence_length, bands: [ [ 1, 100, "a", "gneg" ] ] } })
      expect(fetch.dig("karyotype", "chromosomes", chr_i.chr_accession, "bands")).to eq([ [ 1, 100, "a", "gneg" ] ])
    end
  end

  it "negotiates gzip without changing the map and metadata contract" do
    original = fetch
    get "/api/genome", params: { accession: genome.accession_number },
                       headers: { "Accept-Encoding" => "gzip" }

    expect(response.headers["Content-Encoding"]).to eq("gzip")
    expect(response.headers["Vary"].split(/,\s*/)).to include("Accept-Encoding")
    decoded = Zlib::GzipReader.new(StringIO.new(response.body)).read
    expect(JSON.parse(decoded)).to eq(original)
  end

  it "honours clients that reject gzip and varies the identity response too" do
    get "/api/genome", params: { accession: genome.accession_number },
                       headers: { "Accept-Encoding" => "gzip;q=0, identity" }
    expect(response.headers["Content-Encoding"]).to be_nil
    expect(response.headers["Vary"]).to include("Accept-Encoding")
    expect(response.parsed_body["accession_number"]).to eq(genome.accession_number)
  end

  it "leaves errors and other endpoints uncompressed" do
    get "/api/genome", params: { accession: "missing" }, headers: { "Accept-Encoding" => "gzip" }
    expect(response).to have_http_status(:not_found)
    expect(response.headers["Content-Encoding"]).to be_nil

    get "/api/genomes", headers: { "Accept-Encoding" => "gzip" }
    expect(response).to have_http_status(:ok)
    expect(response.headers["Content-Encoding"]).to be_nil
  end

  it "falls back to accessions and empty metadata for a genome the backfill has not reached" do
    chr_i.update!(name: nil, ucsc_name: nil, molecule_type: nil, role: nil, assembly_unit: nil)
    chr_mt.update!(name: nil, ucsc_name: nil, molecule_type: nil, role: nil, assembly_unit: nil)
    genome.update!(assembly_stats: nil, assembly_info: nil, annotation_info: nil, annotation_release: nil)

    body = fetch
    expect(body["contigs"].map { |c| c["name"] }).to eq([ "NC_001133.9", "NC_001224.1" ])
    expect(body["contigs"].map { |c| c["molecule_type"] }).to eq([ nil, nil ])
    expect(body["assembly_stats"]).to eq({})
    expect(body["annotation_release"]).to be_nil
  end
end
