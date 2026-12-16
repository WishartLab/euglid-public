require "rails_helper"

RSpec.describe SpeciesProfile do
  it "accepts public-domain, CC0 and CC BY or BY-SA images only" do
    %w[CC0 CC\ BY\ 4.0 CC\ BY-SA\ 3.0 CC\ BY-SA\ 2.5\ nl Public\ domain PD-old].each do |licence|
      expect(described_class.free_image_licence?(licence)).to be(true), licence
    end
    [ "CC BY-NC 2.0", "CC BY-ND 4.0", "CC BY-NC-SA 3.0", "GFDL", "Fair use", "", nil, "Attribution" ].each do |licence|
      expect(described_class.free_image_licence?(licence)).to be(false), licence.inspect
    end
  end

  it "rewrites the whole card on a refresh, but a failed refresh keeps a found card" do
    found = { status: "found", matched_name: "Zea mays", article_title: "Maize", extract: "Maize is a cereal.",
              image_sha256: "abc", image_data: "PNG", image_content_type: "image/png" }
    profile = described_class.record!("Zea mays", found)
    expect(profile).to have_attributes(status: "found", image_data: "PNG")

    described_class.record!("Zea mays", status: "failed", error: "timeout")
    expect(profile.reload).to have_attributes(status: "found", extract: "Maize is a cereal.", error: "timeout")

    described_class.record!("Zea mays", status: "found", matched_name: "Zea mays", article_title: "Maize", extract: "New text.")
    expect(profile.reload).to have_attributes(extract: "New text.", image_data: nil, image_sha256: nil, error: nil)

    described_class.record!("Zea mays", status: "not_found", error: nil)
    expect(profile.reload).to have_attributes(status: "not_found", article_title: nil, extract: nil)
  end

  it "builds the card the tree shows, with a cacheable image URL" do
    profile = described_class.record!("Zea mays", status: "found", matched_name: "Zea mays", article_title: "Maize",
                                      article_url: "https://en.wikipedia.org/wiki/Maize", extract: "Maize is a cereal.",
                                      image_sha256: "0123456789abcdef", image_data: "PNG", image_content_type: "image/png",
                                      image_width: 480, image_height: 300, image_author: "Ann", image_licence: "CC BY 4.0")
    card = profile.card_json
    expect(card[:article]).to include(title: "Maize", licence: "CC BY-SA 4.0")
    expect(card[:image]).to include(url: "/api/species_cards/#{profile.id}/image?v=0123456789ab", author: "Ann")
    expect(card.to_json).not_to include("PNG")
  end
end
