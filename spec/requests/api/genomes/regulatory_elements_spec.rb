require "rails_helper"
require "tmpdir"

RSpec.describe "ENCODE regulatory elements", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_000001405.40") }
  let!(:chromosome) { create(:chromosome, genome: genome, chr_accession: "NC_000017.11", ucsc_name: "chr17", sequence_length: 83_257_441) }
  let(:url) { "/api/genomes/#{genome.accession_number}/regulatory_elements" }
  let(:region) { { contig: chromosome.chr_accession, start: 100, stop: 1000 } }

  def bed(id, start, stop, klass, score = 2)
    [ "chr17", start, stop, "EH38E#{id}", 0, ".", start, stop, "255,0,0", klass, score, 1.5, -1.2, 0 ].join("\t") + "\n"
  end

  around do |example|
    Dir.mktmpdir do |dir|
      @root = Pathname.new(dir)
      sources = %w[registry liver].map { |id| { id: id, file: "#{id}.bb", label: id } }
      @manifest = { assembly: "GRCh38", element_count: 3, sources: sources, chromosomes: { chr17: 83_257_441 } }
      @root.join("manifest.json").write(@manifest.to_json)
      sources.each { |s| @root.join(s[:file]).write("fixture") }
      example.run
    end
  end

  before do
    allow(RegulatoryData::Elements).to receive(:root).and_return(@root)
    allow(RegulatoryData::Elements).to receive(:run) do |*args|
      if args[-2].end_with?("liver.bb")
        bed(1, 99, 150, "Low-DNase", -0.5) + bed(2, 200, 230, "Promoter", 3)
      else
        bed(1, 99, 150, "Distal enhancer") + bed(2, 200, 230, "Promoter")
      end
    end
  end

  it "converts half-open BED coordinates once and keeps biosample evidence distinct" do
    get url, params: region.merge(biosample: "liver")
    expect(response).to have_http_status(:ok)
    body = response.parsed_body
    expect(body["elements"].first).to include("start" => 100, "stop" => 150, "class" => "Low-DNase", "registry_class" => "Distal enhancer")
    expect(body["elements"].first["scores"]["DNase"]).to eq(-0.5)
    expect(body["elements"].first["registry_scores"]["DNase"]).to eq(2)
    expect(RegulatoryData::Elements).to have_received(:run).with(anything, "-chrom=chr17", "-start=99", "-end=1000", anything, "stdout").twice
  end

  it "filters biosample accessibility before counting and binning" do
    get url, params: region.merge(biosample: "liver", accessible_only: "1")
    expect(response.parsed_body["total"]).to eq(1)
    expect(response.parsed_body["density"].sum).to eq(1)
    expect(response.parsed_body["elements"].first["class"]).to eq("Promoter")
  end

  it "pages deterministically while density covers the complete filtered interval" do
    page = RegulatoryData::Elements::PAGE_SIZE
    allow(RegulatoryData::Elements).to receive(:run).and_return((1..page + 50).map { |id| bed(id, id + 100, id + 102, "Promoter") }.join)
    get url, params: region
    first = response.parsed_body
    expect(first).to include("total" => page + 50, "has_more" => true, "page_size" => page)
    expect(first["elements"].size).to eq(page)
    expect(first["density"].sum).to eq(page + 50)
    get url, params: region.merge(offset: page)
    second = response.parsed_body
    expect(second["elements"].size).to eq(50)
    expect(second["has_more"]).to be(false)
    expect(first["elements"].map { |r| r["id"] } & second["elements"].map { |r| r["id"] }).to be_empty
  end

  it "resolves a gene ID and collapses identical imported loci" do
    allow_duplicate_gene_rows!
    2.times { create(:gene, genome: genome, chromosome_accession: chromosome.chr_accession, symbol: "TP53", gene_id: 7157, start: 50_000, stop: 51_000) }
    get url, params: { gene: "7157" }
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body["region"]).to include("start" => 25_000, "stop" => 76_000, "gene" => "TP53")
  end

  it "rejects ambiguous genes instead of assigning a guessed locus" do
    [ 50_000, 80_000 ].each { |pos| create(:gene, genome: genome, chromosome_accession: chromosome.chr_accession, symbol: "TP53", start: pos, stop: pos + 100) }
    get url, params: { gene: "TP53" }
    expect(response).to have_http_status(:bad_request)
    expect(response.parsed_body["error"]).to match(/multiple loci/)
  end

  it "rejects oversized, reversed, off-chromosome and malformed intervals before reading artifacts" do
    [ { stop: 1_000_100 }, { start: 0 }, { start: 200, stop: 100 }, { start: "bad" }, { stop: 83_257_442 } ].each do |invalid|
      get url, params: region.merge(invalid)
      expect(response).to have_http_status(:bad_request)
    end
    expect(RegulatoryData::Elements).not_to have_received(:run)
  end

  it "rejects a reference-length mismatch" do
    chromosome.update!(sequence_length: 83_257_440)
    get url, params: region
    expect(response).to have_http_status(:bad_request)
    expect(response.parsed_body["error"]).to match(/reference/)
  end

  it "rejects unknown samples and negative pages" do
    [ { biosample: "../../secret" }, { offset: -1 } ].each do |invalid|
      get url, params: region.merge(invalid)
      expect(response).to have_http_status(:bad_request)
    end
  end

  it "reports missing artifacts as failure rather than empty evidence" do
    @root.join("registry.bb").delete
    get url, params: region
    expect(response).to have_http_status(:service_unavailable)
    expect(response.parsed_body["error"]).to match(/missing/)
  end

  it "rejects mismatched registry and biosample intervals" do
    allow(RegulatoryData::Elements).to receive(:run) do |*args|
      bed(1, args[-2].end_with?("liver.bb") ? 101 : 99, 150, "Promoter")
    end
    get url, params: region.merge(biosample: "liver")
    expect(response).to have_http_status(:service_unavailable)
  end

  it "reports reader failures and unexpected schemas explicitly" do
    allow(RegulatoryData::Elements).to receive(:run).and_return("chr17\t99\t150\tENCODE3\n")
    get url, params: region
    expect(response).to have_http_status(:service_unavailable)
    allow(RegulatoryData::Elements).to receive(:run).and_raise(RegulatoryData::Elements::Unavailable, "Reader failed")
    get url, params: region
    expect(response).to have_http_status(:service_unavailable)
  end

  it "reports setup and unsupported assemblies without pretending an empty result" do
    @root.join("manifest.json").delete
    get url
    expect(response.parsed_body).to include("supported" => true, "available" => false)
    genome.update!(accession_number: "GCF_OTHER.1")
    get "/api/genomes/GCF_OTHER.1/regulatory_elements"
    expect(response.parsed_body).to include("supported" => false, "available" => false)
    expect(RegulatoryData::Elements).not_to have_received(:run)
  end

  it "returns 404 for an unknown genome" do
    get "/api/genomes/unknown/regulatory_elements"
    expect(response).to have_http_status(:not_found)
  end
end
