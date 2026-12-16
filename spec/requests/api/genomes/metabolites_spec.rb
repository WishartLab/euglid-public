require "rails_helper"

RSpec.describe "The genome metabolome API", type: :request do
  let(:genome) { create(:genome, accession_number: "GCF_000146045.2") }
  let(:other)  { create(:genome) }

  let!(:glutamate) do
    create(:metabolite, name: "L-glutamate", formula: "C5H9NO4", average_mass: 147.13, mono_mass: 147.05,
                        chebi_id: "CHEBI:29985", hmdb_id: "HMDB0000148", smiles: "N[C@@H](CCC(O)=O)C(O)=O")
  end
  let!(:atp) { create(:metabolite, name: "ATP", formula: "C10H16N5O13P3", smiles: "Nc1ncnc2n(cnc12)C1OC(COP(O)(=O)OP(O)(=O)OP(O)(O)=O)C(O)C1O") }
  let!(:water) { create(:metabolite, name: "water", formula: "H2O", smiles: "O") }
  let!(:not_exportable) { create(:metabolite, euklid_id: "Eug999999", name: "Not exportable", export: false) }
  let!(:elsewhere) { create(:metabolite, name: "Not in yeast") }

  before do
    [ glutamate, atp, water ].each { |m| Metabolome.create!(genome: genome, metabolite: m) }
    Metabolome.create!(genome: genome, metabolite: not_exportable)
    Metabolome.create!(genome: other, metabolite: elsewhere)
  end

  def page(params = {})
    get "/api/genomes/#{genome.accession_number}/metabolites", params: params
    JSON.parse(response.body)
  end

  describe "GET /api/genomes/:accession/metabolites" do
    it "lists only this genome's exportable metabolites, by EUGLID ID, with what the table and structure need" do
      body = page

      expect(response).to have_http_status(:ok)
      expect(body).to include("genome_accession" => "GCF_000146045.2", "total" => 3, "metabolome_size" => 3,
                              "page" => 1, "next_page" => nil)
      expect(body["metabolites"].map { |m| m["euklid_id"] }).to eq([ glutamate, atp, water ].map(&:euklid_id))
      expect(body["metabolites"].first).to include(
        "euklid_id" => glutamate.euklid_id, "formula" => "C5H9NO4", "average_mass" => 147.13, "mono_mass" => 147.05,
        "chebi_id" => "CHEBI:29985", "hmdb_id" => "HMDB0000148", "smiles" => "N[C@@H](CCC(O)=O)C(O)=O"
      )
    end

    it "pages through the metabolome" do
      first = page(per_page: 2)
      second = page(per_page: 2, page: 2)

      expect(first["metabolites"].size).to eq(2)
      expect(first["next_page"]).to eq(2)
      expect(second["metabolites"].map { |m| m["euklid_id"] }).to eq([ water.euklid_id ])
      expect(second["next_page"]).to be_nil
    end

    it "searches names, formulas and identifiers, and still reports the whole metabolome's size" do
      expect(page(q: "glut")).to include("total" => 1, "metabolome_size" => 3, "query" => "glut")
      expect(page(q: "h2o")["metabolites"].map { |m| m["name"] }).to eq([ "water" ])
      expect(page(q: "hmdb0000148")["metabolites"].map { |m| m["name"] }).to eq([ "L-glutamate" ])
      expect(page(q: "100%")["total"]).to eq(0)
    end

    it "lists a metabolite once even when its metabolome row is duplicated" do
      Metabolome.new(genome: genome, metabolite: water).save!(validate: false)

      expect(page["total"]).to eq(3)
    end

    it "refuses out-of-range paging and an unknown genome" do
      get "/api/genomes/#{genome.accession_number}/metabolites", params: { per_page: 500 }
      expect(response).to have_http_status(:bad_request)

      get "/api/genomes/GCF_999999999.1/metabolites"
      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET /api/genomes/:accession/metabolites/download" do
    it "downloads the whole metabolome as a TSV named for the genome" do
      get "/api/genomes/#{genome.accession_number}/metabolites/download"

      expect(response).to have_http_status(:ok)
      expect(response.media_type).to eq("text/tab-separated-values")
      expect(response.headers["Content-Disposition"]).to include("GCF_000146045.2_metabolome.tsv")

      rows = response.body.lines.map { |line| line.chomp.split("\t", -1) }
      expect(rows.first).to eq(%w[euglid_id name formula average_mass mono_mass smiles inchikey chebi_id hmdb_id])
      expect(rows.drop(1).map(&:first)).to eq([ glutamate, atp, water ].map(&:euklid_id))
    end

    it "answers 404 for an unknown genome" do
      get "/api/genomes/GCF_999999999.1/metabolites/download"

      expect(response).to have_http_status(:not_found)
    end
  end

  describe "GET /genome/:accession/metabolites" do
    it "sends old links to the metabolome section of the genome page" do
      get "/genome/#{genome.accession_number}/metabolites"

      expect(response).to redirect_to("/genome/#{genome.accession_number}#metabolites")
      expect(response).to have_http_status(:moved_permanently)
    end
  end
end
