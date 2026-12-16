require "rails_helper"

RSpec.describe "GET /api/genomes/:accession/gene_search", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_000001405.40") }
  let(:path)   { "/api/genomes/#{genome.accession_number}/gene_search" }

  let!(:brca1) do
    create(:gene, genome: genome, gene_id: 672, symbol: "BRCA1", locus_tag: nil, name: "BRCA1 DNA repair associated",
                  chromosome_accession: "NC_000017.11", start: 43_044_295, stop: 43_125_483,
                  biotype_family: "PROTEIN_CODING", gene_synonyms: [ "RNF53", "BRCC1" ],
                  transcript_accession: "NM_007294.4", protein_accession: "NP_009225.1", uniprot_accession: "P38398")
  end
  # Another isoform of BRCA1, known only to `transcripts`.
  let!(:isoform) do
    create(:transcript, genome: genome, ncbi_gene_id: "672", chromosome_accession: "NC_000017.11",
                        transcript_accession: "NM_007300.4", protein_accession: "NP_009231.2", is_representative: false)
  end
  # A pseudoautosomal gene: one GeneID, a row on X and a row on Y.
  let!(:shox_x) do
    create(:gene, genome: genome, gene_id: 6473, symbol: "SHOX", chromosome_accession: "NC_000023.11", start: 624_344, stop: 659_411)
  end
  let!(:shox_y) do
    create(:gene, genome: genome, gene_id: 6473, symbol: "SHOX", chromosome_accession: "NC_000024.10", start: 624_344, stop: 659_411)
  end
  # The same GeneID in another assembly is not this genome's gene.
  let!(:elsewhere) { create(:gene, gene_id: 672, symbol: "BRCA1", gene_synonyms: [ "RNF53" ], chromosome_accession: "NC_060941.1") }

  def search(query)
    get path, params: { q: query }
    JSON.parse(response.body)
  end

  it "finds a gene by what the map does not carry: a synonym, any isoform's accession, a UniProt accession" do
    expect(search("rnf53")["genes"]).to contain_exactly(include("gene_id" => 672, "matched" => "synonym RNF53"))
    expect(search("NM_007300.4")["genes"]).to contain_exactly(include("symbol" => "BRCA1", "matched" => "isoform NM_007300.4"))
    expect(search("np_009231")["genes"]).to contain_exactly(include("symbol" => "BRCA1", "matched" => "isoform NP_009231"))
    expect(search("NM_007294")["genes"].first).to include("symbol" => "BRCA1", "matched" => "transcript NM_007294")
    expect(search("P38398-2")["genes"]).to contain_exactly(include("gene_id" => 672, "matched" => "UniProt P38398-2"))
  end

  it "answers a symbol or Gene ID once per locus, with the coordinates to move to" do
    body = search("672")
    expect(response).to have_http_status(:ok)
    expect(body).to include("genome_accession" => "GCF_000001405.40", "query" => "672")
    expect(body["genes"]).to eq([
      { "gene_id" => 672, "symbol" => "BRCA1", "name" => "BRCA1 DNA repair associated", "locus_tag" => nil,
        "chromosome_accession" => "NC_000017.11", "start" => 43_044_295, "stop" => 43_125_483,
        "biotype_family" => "PROTEIN_CODING", "gene_type" => brca1.gene_type, "matched" => "Gene ID" }
    ])
    expect(search("shox")["genes"].map { |g| g["chromosome_accession"] }).to contain_exactly("NC_000023.11", "NC_000024.10")
  end

  it "returns nothing for text that is no identifier, and refuses a blank or unknown genome" do
    expect(search("DNA repair")["genes"]).to eq([])
    get path, params: { q: " " }
    expect(response).to have_http_status(:bad_request)
    get "/api/genomes/GCF_NOPE.1/gene_search", params: { q: "BRCA1" }
    expect(response).to have_http_status(:not_found)
  end
end
