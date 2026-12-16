require "rails_helper"

# The gene card's structure lookup over the wire: what is sent to the
# bioservice for a reference gene, what comes back, and what is refused and why.
RSpec.describe "Gene protein structures", type: :request do
  let(:protein) { "MSTVLKQRAPEGHWYTCDFINMSTVLKQRAPEGHWYTCDFIN*" }
  let!(:gene) do
    create(:gene, symbol: "ITCH", protein_sequence: protein, transcript_accession: "NM_031483.7",
                  protein_accession: "NP_113671.3", uniprot_accession: "Q96J02", uniprot_isoform: "Q96J02-2")
  end
  let(:resolved) do
    {
      "uniprot_accession" => "Q96J02", "uniprot_isoform" => "Q96J02-2", "position" => nil,
      "sequence_md5" => "abc",
      "structures" => [
        { "tier" => "experimental", "source" => "pdb", "id" => "3TUG", "chain" => "A",
          "file" => "pdb/3tug/entry.cif", "pae_file" => nil, "residue" => nil,
          "coverage" => { "first" => 484, "last" => 856, "observed" => 334, "fraction" => 0.3875 } },
        { "tier" => "predicted", "source" => "afdb", "id" => "AF-Q96J02-2-F1", "chain" => "A",
          "file" => "afdb/AF-Q96J02-2-F1-v6/model.cif", "pae_file" => "afdb/AF-Q96J02-2-F1-v6/pae.json",
          "residue" => nil, "exact_sequence" => true }
      ],
      "superposition" => { "fixed" => "3TUG", "moving" => "AF-Q96J02-2-F1", "fit_scope" => "whole chain" },
      "pdb_candidates" => [ { "id" => "3TUG", "chain" => "A", "first" => 484, "last" => 856 } ],
      "unavailable" => [], "notes" => []
    }
  end

  def structure_of(gene_id, ip: "203.0.113.9")
    get "/api/genes/#{gene_id}/protein_structure", headers: { "REMOTE_ADDR" => ip }
  end

  def body = JSON.parse(response.body)

  it "sends only the accession, isoform and stored protein, and answers with same-origin file URLs" do
    expect(BioServiceClient).to receive(:resolve_structure).with(
      uniprot_accession: "Q96J02", uniprot_isoform: "Q96J02-2", sequence: protein
    ).and_return(resolved)

    structure_of(gene.id)

    expect(response).to have_http_status(:ok)
    expect(body["status"]).to eq("resolved")
    expect(body["gene"]).to include("symbol" => "ITCH", "uniprot_accession" => "Q96J02", "protein_length" => 42)
    expect(body["structures"].map { |s| s["url"] })
      .to eq(%w[/api/structures/pdb/3tug/entry.cif /api/structures/afdb/AF-Q96J02-2-F1-v6/model.cif])
    expect(body["structures"].last["pae_url"]).to eq("/api/structures/afdb/AF-Q96J02-2-F1-v6/pae.json")
    expect(body["pdb_candidates"].first["id"]).to eq("3TUG")
    expect(body).not_to include("sequence_md5", "uniprot_accession")
  end

  it "says so when neither source has the protein" do
    allow(BioServiceClient).to receive(:resolve_structure)
      .and_return(resolved.merge("structures" => [], "superposition" => nil, "pdb_candidates" => [],
                                 "notes" => [ "AlphaFold DB has no model of this protein." ]))

    structure_of(gene.id)

    expect(body["status"]).to eq("no_structure")
    expect(body["notes"]).to eq([ "AlphaFold DB has no model of this protein." ])
  end

  it "does not ask about a gene with no UniProt entry" do
    gene.update!(uniprot_accession: nil)
    expect(BioServiceClient).not_to receive(:resolve_structure)

    structure_of(gene.id)

    expect(response).to have_http_status(:ok)
    expect(body).to include("status" => "no_uniprot", "structures" => [], "pdb_candidates" => [])
    expect(body["reason"]).to include("ITCH has no UniProt entry")
  end

  it "does not ask about a gene with no stored protein" do
    gene.update!(protein_sequence: nil)
    expect(BioServiceClient).not_to receive(:resolve_structure)

    structure_of(gene.id)

    expect(body["status"]).to eq("no_protein")
  end

  it "is a 404 for a gene that does not exist" do
    structure_of(gene.id + 1000)

    expect(response).to have_http_status(:not_found)
  end

  it "is a 503, not an empty card, when the structures cannot be looked up" do
    allow(BioServiceClient).to receive(:resolve_structure)
      .and_raise(BioServiceClient::Unavailable.new("Bio service unavailable: connection refused"))

    structure_of(gene.id)

    expect(response).to have_http_status(:service_unavailable)
    expect(body["error"]).to match(/cannot be fetched right now/)
  end

  describe "rate limiting" do
    around do |example|
      original_store = Rack::Attack.cache.store
      Rack::Attack.enabled = true
      Rack::Attack.cache.store = ActiveSupport::Cache::MemoryStore.new
      example.run
    ensure
      Rack::Attack.enabled = false
      Rack::Attack.cache.store = original_store
      Rack::Attack.reset!
    end

    it "holds one client to 60 lookups in ten minutes, and leaves others alone" do
      allow(BioServiceClient).to receive(:resolve_structure).and_return(resolved)

      60.times { structure_of(gene.id) }
      expect(response).to have_http_status(:ok)

      structure_of(gene.id)
      expect(response).to have_http_status(:too_many_requests)

      structure_of(gene.id, ip: "198.51.100.7")
      expect(response).to have_http_status(:ok)
    end
  end
end
