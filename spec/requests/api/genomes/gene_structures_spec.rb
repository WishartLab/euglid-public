require "rails_helper"

RSpec.describe "GET /api/genomes/:accession/gene_structures", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_STRUCT_TEST.1") }
  let(:path)   { "/api/genomes/#{genome.accession_number}/gene_structures" }

  let!(:representative) do
    create(:transcript, genome: genome, chromosome_accession: "NC_001133.9",
                        gene_symbol: "SNC1", transcript_gff_id: "rna-rep",
                        exons: [ [ 1000, 1100 ], [ 1300, 1500 ] ], exon_count: 2,
                        start: 1000, stop: 1500, is_representative: true)
  end

  let!(:isoform) do
    create(:transcript, genome: genome, chromosome_accession: "NC_001133.9",
                        gene_symbol: "SNC1", transcript_gff_id: "rna-alt",
                        exons: [ [ 1000, 1500 ] ], exon_count: 1,
                        start: 1000, stop: 1500, is_representative: false)
  end

  let!(:other_contig) do
    create(:transcript, genome: genome, chromosome_accession: "NC_OTHER.1",
                        transcript_gff_id: "rna-other", start: 1000, stop: 1500)
  end

  it "returns representative transcripts overlapping the window" do
    get path, params: { contig: "NC_001133.9", start: 900, stop: 1600 }

    expect(response).to have_http_status(:ok)
    body = JSON.parse(response.body)
    expect(body["total"]).to eq(1)
    expect(body["truncated"]).to be(false)
    expect(body["features"].first["meta"]["Gene Symbol"]).to eq("SNC1")
  end

  # The `locations` array is the whole point: cgview-js draws each entry as a
  # block and joins them with thin connector arcs.
  it "ships exon ranges as CGView `locations`" do
    get path, params: { contig: "NC_001133.9", start: 900, stop: 1600 }

    feature = JSON.parse(response.body)["features"].first
    expect(feature["locations"]).to eq([ [ 1000, 1100 ], [ 1300, 1500 ] ])
    expect(feature["start"]).to eq(1000)
    expect(feature["stop"]).to eq(1500)
    expect(feature["source"]).to eq("GENE_STRUCTURE")
  end

  it "includes non-representative isoforms only when asked" do
    get path, params: { contig: "NC_001133.9", start: 900, stop: 1600, all_isoforms: "1" }

    body = JSON.parse(response.body)
    expect(body["total"]).to eq(2)
    expect(body["all_isoforms"]).to be(true)
  end

  it "scopes results to the requested contig" do
    get path, params: { contig: "NC_OTHER.1", start: 900, stop: 1600 }

    body = JSON.parse(response.body)
    expect(body["total"]).to eq(1)
    expect(body["features"].first["contig"]).to eq("NC_OTHER.1")
  end

  it "returns an empty feature list for a window with no transcripts" do
    get path, params: { contig: "NC_001133.9", start: 50_000, stop: 60_000 }

    body = JSON.parse(response.body)
    expect(response).to have_http_status(:ok)
    expect(body["total"]).to eq(0)
    expect(body["features"]).to eq([])
  end

  it "flags a truncated window so the client can keep the gene-level track" do
    get path, params: { contig: "NC_001133.9", start: 1, stop: 100_000, limit: 1, all_isoforms: "1" }

    body = JSON.parse(response.body)
    expect(body["truncated"]).to be(true)
    expect(body["features"].size).to eq(1)
  end

  it "requires a contig" do
    get path, params: { start: 1, stop: 100 }

    expect(response).to have_http_status(:bad_request)
    expect(JSON.parse(response.body)["error"]).to match(/contig is required/)
  end

  it "rejects an inverted window" do
    get path, params: { contig: "NC_001133.9", start: 500, stop: 100 }

    expect(response).to have_http_status(:bad_request)
  end

  it "404s for an unknown genome" do
    get "/api/genomes/GCF_NOPE.1/gene_structures", params: { contig: "x", start: 1, stop: 2 }

    expect(response).to have_http_status(:not_found)
  end

  it "does not leak another genome's transcripts" do
    other = create(:genome, accession_number: "GCF_STRUCT_OTHER.1")
    create(:transcript, genome: other, chromosome_accession: "NC_001133.9",
                        start: 1000, stop: 1500)

    get path, params: { contig: "NC_001133.9", start: 900, stop: 1600 }

    expect(JSON.parse(response.body)["total"]).to eq(1)
  end

  describe "availability flag on GET /api/genome" do
    it "is true once the genome has transcripts" do
      genome.update!(cgview_json: { "cgview" => { "features" => [] } })
      get "/api/genome", params: { accession: genome.accession_number }

      expect(JSON.parse(response.body)["has_gene_structures"]).to be(true)
    end

    it "is false for a genome that has not had the enrichment pass" do
      bare = create(:genome, accession_number: "GCF_NOSTRUCT.1",
                             cgview_json: { "cgview" => { "features" => [] } })
      get "/api/genome", params: { accession: bare.accession_number }

      expect(JSON.parse(response.body)["has_gene_structures"]).to be(false)
    end
  end
end
