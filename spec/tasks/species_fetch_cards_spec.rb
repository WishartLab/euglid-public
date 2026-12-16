require "rails_helper"
require "rake"

RSpec.describe "species:fetch_cards" do
  before(:all) { Rails.application.load_tasks unless Rake::Task.task_defined?("species:fetch_cards") }
  after { Rake::Task["species:fetch_cards"].reenable }

  it "fetches each live species without a settled card, once, with its NCBI names, and records it" do
    create(:genome, species: "Zea mays", other_names: "Zea mays subsp. mays\nmaize")
    create(:genome, species: "Zea mays", other_names: "maize\ncorn")
    create(:genome, species: "Retired species", status: "suppressed")
    create(:genome, species: "Already done")
    SpeciesProfile.record!("Already done", status: "not_found")
    SpeciesProfile.record!("Tried before", status: "failed", error: "timeout")
    create(:genome, species: "Tried before")
    asked = []
    passed = {}
    fetcher = instance_double(SpeciesCardFetcher)
    allow(SpeciesCardFetcher).to receive(:new).and_return(fetcher)
    allow(fetcher).to receive(:call) do |name, synonyms: []|
      asked << name
      passed[name] = synonyms
      { status: "found", matched_name: name, article_title: name, extract: "#{name} is a species." }
    end

    expect { Rake::Task["species:fetch_cards"].invoke }.to output(/2 found text only, 0 not found, 0 failed/).to_stdout
    expect(asked).to contain_exactly("Zea mays", "Tried before")
    # Each species gets the other names NCBI files it under, from all its genomes.
    expect(passed["Zea mays"]).to contain_exactly("Zea mays subsp. mays", "maize", "corn")
    expect(passed["Tried before"]).to eq([])
    expect(SpeciesProfile.find_by(species: "Tried before")).to have_attributes(status: "found", error: nil)
  end
end
