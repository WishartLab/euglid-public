require "rails_helper"

RSpec.describe "Species cards API", type: :request do
  let!(:maize) do
    SpeciesProfile.record!("Zea mays", status: "found", matched_name: "Zea mays", article_title: "Maize",
                           article_url: "https://en.wikipedia.org/wiki/Maize", extract: "Maize is a cereal.",
                           image_sha256: Digest::SHA256.hexdigest("PNGDATA"), image_data: "PNGDATA",
                           image_content_type: "image/png", image_width: 480, image_height: 300,
                           image_author: "Ann", image_licence: "CC BY 4.0",
                           image_page_url: "https://commons.wikimedia.org/wiki/File:Maize.png")
  end

  it "serves a found card by species name, without the image bytes" do
    get "/api/species_cards", params: { species: "Zea mays" }

    expect(response).to have_http_status(:ok)
    body = JSON.parse(response.body)
    expect(body.dig("article", "extract")).to eq("Maize is a cereal.")
    expect(body.dig("image", "url")).to start_with("/api/species_cards/#{maize.id}/image?v=")
    expect(response.body).not_to include("PNGDATA")
    expect(response.headers["Cache-Control"]).to include("public")
  end

  it "answers null for a species with no card, so browsers log nothing, and 400 without a name" do
    SpeciesProfile.record!("Kwoniella botswanensis", status: "not_found")
    get "/api/species_cards", params: { species: "Kwoniella botswanensis" }
    expect(response).to have_http_status(:ok)
    expect(response.parsed_body).to be_nil
    get "/api/species_cards", params: { species: "Never fetched" }
    expect(response).to have_http_status(:ok)
    expect(response.body).to eq("null")
    get "/api/species_cards"
    expect(response).to have_http_status(:bad_request)
  end

  it "serves the image itself, cacheable for good, and only raster types" do
    get "/api/species_cards/#{maize.id}/image"

    expect(response).to have_http_status(:ok)
    expect(response.body).to eq("PNGDATA")
    expect(response.media_type).to eq("image/png")
    expect(response.headers["Cache-Control"]).to include("max-age=#{1.year.to_i}", "public")
    expect(response.headers["X-Content-Type-Options"]).to eq("nosniff")

    maize.update!(image_content_type: "image/svg+xml")
    get "/api/species_cards/#{maize.id}/image"
    expect(response).to have_http_status(:not_found)
    get "/api/species_cards/0/image"
    expect(response).to have_http_status(:not_found)
  end
end
