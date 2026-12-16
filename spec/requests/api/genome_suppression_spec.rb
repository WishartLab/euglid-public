require "rails_helper"

# A genome retired by genomes:sync_reference_list is no longer offered or
# buildable from the browser.
RSpec.describe "Retired genomes in the API", type: :request do
  include Devise::Test::IntegrationHelpers

  let!(:retired) do
    create(:genome, accession_number: "GCF_000208745.1", species: "Theobroma cacao",
                    status: "suppressed", superseded_by: "GCF_053813885.1")
  end

  it "refuses even an admin's reference build and names the replacement" do
    sign_in User.create!(email: "retired-admin@example.test", password: "correct-horse-battery-staple", admin: true)

    expect {
      post "/api/jobs/reference", params: { accession: "GCF_000208745.1" }, headers: { "REMOTE_ADDR" => "203.0.113.9" }
    }.not_to change(Job, :count)

    expect(response).to have_http_status(:unprocessable_entity)
    expect(response.parsed_body["error"]).to eq("GCF_000208745.1 has been retired; use GCF_053813885.1 instead")
  end

  it "leaves retired genomes out of autocomplete" do
    live = create(:genome, accession_number: "GCF_000208745.9", species: "Theobroma cacao", status: "reference")

    get "/api/genomes/autocomplete", params: { q: "Theobroma" }

    expect(response.parsed_body.map { |g| g["accession_number"] }).to eq([ live.accession_number ])
  end

  it "leaves retired genomes out of taxonomy search" do
    live = create(:genome, accession_number: "GCF_000208745.9", species: "Theobroma cacao", status: "reference")

    get "/api/genomes/taxonomy/search", params: { query: "Theobroma" }

    expect(response.parsed_body["results"].map { |g| g["accession_number"] }).to eq([ live.accession_number ])
  end
end
