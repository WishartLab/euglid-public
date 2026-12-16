require "rails_helper"

RSpec.describe "GET /api/genomes/:accession/gene_sequence", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_SEQ_TEST.1") }
  let!(:chromosome) { create(:chromosome, genome: genome, chr_accession: "NC_SEQ.1") }
  let(:contig_seq) { (1..60).map { |i| "ACGT"[(i - 1) % 4] }.join }

  let!(:transcript) do
    create(:transcript, genome: genome, chromosome_accession: "NC_SEQ.1",
                        ncbi_gene_id: "4242", transcript_accession: "NM_SEQ.1",
                        exons: [ [ 11, 20 ], [ 41, 50 ] ], exon_count: 2,
                        start: 11, stop: 50, is_representative: true)
  end

  before do
    allow(ReferenceSequence).to receive(:window) { |_c, from, to, **_o| contig_seq[from..to] }
  end

  def fetch(params = {})
    get "/api/genomes/#{genome.accession_number}/gene_sequence",
        params: { geneID: 4242, contig: "NC_SEQ.1" }.merge(params)
    JSON.parse(response.body)
  end

  it "returns the exon/intron segmentation for the gene's representative transcript" do
    body = fetch
    expect(response).to have_http_status(:ok)
    expect(body["exon_count"]).to eq(2)
    expect(body["intron_count"]).to eq(1)
    expect(body["has_sequence"]).to be(true)
    expect(body["segments"].map { |s| s["kind"] }).to eq(%w[exon intron exon])
  end

  it "reports the intron boundaries derived from the exon gap" do
    intron = fetch["segments"].find { |s| s["kind"] == "intron" }
    expect([ intron["start"], intron["stop"], intron["length"] ]).to eq([ 21, 40, 20 ])
  end

  it "selects a specific isoform when asked" do
    create(:transcript, genome: genome, chromosome_accession: "NC_SEQ.1",
                        ncbi_gene_id: "4242", transcript_accession: "NM_ALT.1",
                        transcript_gff_id: "rna-alt",
                        exons: [ [ 11, 50 ] ], exon_count: 1,
                        start: 11, stop: 50, is_representative: false)

    body = fetch(transcript: "NM_ALT.1")
    expect(body["transcript_accession"]).to eq("NM_ALT.1")
    expect(body["exon_count"]).to eq(1)
  end

  it "finds a chosen isoform on the gene's own contig when its accession is also on another" do
    # A pseudoautosomal transcript keeps its accession on X and on Y.
    create(:chromosome, genome: genome, chr_accession: "NC_SEQ_Y.1")
    create(:transcript, genome: genome, chromosome_accession: "NC_SEQ_Y.1", ncbi_gene_id: "4242",
                        transcript_accession: "NM_SEQ.1", transcript_gff_id: "rna-y",
                        exons: [ [ 11, 50 ] ], exon_count: 1, start: 11, stop: 50, is_representative: true)

    expect(fetch(transcript: "NM_SEQ.1", contig: "NC_SEQ.1")["exon_count"]).to eq(2)
    expect(fetch(transcript: "NM_SEQ.1", contig: "NC_SEQ_Y.1")["exon_count"]).to eq(1)
  end

  it "prefers the representative transcript when several exist" do
    create(:transcript, genome: genome, chromosome_accession: "NC_SEQ.1",
                        ncbi_gene_id: "4242", transcript_accession: "NM_ALT.1",
                        transcript_gff_id: "rna-alt", exons: [ [ 11, 50 ] ],
                        exon_count: 1, start: 11, stop: 50, is_representative: false)

    expect(fetch["transcript_accession"]).to eq("NM_SEQ.1")
  end

  it "404s for an unknown genome" do
    get "/api/genomes/GCF_NOPE.1/gene_sequence", params: { geneID: 4242 }
    expect(response).to have_http_status(:not_found)
  end

  it "404s when the gene has no transcripts" do
    expect(fetch(geneID: 999_999)["error"]).to be_present
    expect(response).to have_http_status(:not_found)
  end

  it "does not reach into another genome's transcripts" do
    other = create(:genome, accession_number: "GCF_SEQ_OTHER.1")
    create(:transcript, genome: other, chromosome_accession: "NC_SEQ.1",
                        ncbi_gene_id: "5555", transcript_accession: "NM_OTHER.1")

    get "/api/genomes/#{genome.accession_number}/gene_sequence", params: { geneID: 5555 }
    expect(response).to have_http_status(:not_found)
  end
end
