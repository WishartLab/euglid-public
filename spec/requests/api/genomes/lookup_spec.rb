require "rails_helper"

# What the View Reference Genome tab opens or explains. A genome EUGLID holds
# answers from the database alone; only an accession it does not hold is asked
# about at NCBI, through the bioservice.
RSpec.describe "GET /api/genomes/lookup/:accession", type: :request do
  it "reports a built genome without asking NCBI" do
    create(:genome, accession_number: "GCF_000146045.2", status: "complete")
    expect(BioServiceClient).not_to receive(:get)

    get "/api/genomes/lookup/GCF_000146045.2"

    expect(response).to have_http_status(:ok)
    expect(response.parsed_body).to include("status" => "found", "is_built" => true, "genome_status" => "complete")
  end

  it "reports an unbuilt genome's status without asking NCBI" do
    create(:genome, accession_number: "GCF_018294505.1", status: "failed")
    expect(BioServiceClient).not_to receive(:get)

    get "/api/genomes/lookup/GCF_018294505.1"

    expect(response.parsed_body).to include("status" => "found", "is_built" => false, "genome_status" => "failed",
                                            "message" => "EUGLID has not built this genome yet")
  end

  it "says an NCBI assembly is not in the collection" do
    allow(BioServiceClient).to receive(:get).with("/accession/GCF_000001735.4/summary")
                                            .and_return({ "reports" => [ { "accession" => "GCF_000001735.4" } ] })

    get "/api/genomes/lookup/GCF_000001735.4"

    expect(response.parsed_body).to include("status" => "valid", "in_database" => false,
                                            "message" => "Valid RefSeq accession, not in EUGLID's collection.")
  end

  it "answers 503 once when the bioservice is down" do
    allow(BioServiceClient).to receive(:get).and_raise(BioServiceClient::Unavailable.new("connection refused"))

    get "/api/genomes/lookup/GCF_000001735.4"

    expect(response).to have_http_status(:service_unavailable)
    expect(response.parsed_body["detail"]).to eq("Bioservice is currently unavailable. Please try again later.")
  end
end
