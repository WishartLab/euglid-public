require "rails_helper"

RSpec.describe GenomeTaxonomyRepair do
  let(:hymenoptera) do
    { "kingdom" => "Metazoa", "phylum" => "Arthropoda", "class" => "Insecta", "order" => "Hymenoptera" }
  end

  it "picks genomes with a blank kingdom or a kingdom name as their phylum" do
    shifted = create(:genome, organism_id: 7454, kingdom: nil, phylum: "Metazoa", class_name: "Arthropoda")
    blank   = create(:genome, organism_id: 1_437_191, kingdom: nil, phylum: nil)
    protist = create(:genome, organism_id: 484_906, kingdom: "", phylum: "Apicomplexa")
    create(:genome, organism_id: 9606, kingdom: "Metazoa", phylum: "Chordata")
    create(:genome, organism_id: nil, kingdom: nil)
    create(:genome, organism_id: 7460, kingdom: nil, status: "suppressed")

    expect(described_class.candidates).to contain_exactly(shifted, blank, protist)
  end

  it "plans NCBI's ranks for shifted and blank rows, and leaves protists alone" do
    wasp = create(:genome, organism_id: 7454, species: "Vespula", kingdom: nil, phylum: "Metazoa",
                           class_name: "Arthropoda", order_name: "Insecta", family: "Hymenoptera", genus: "Vespidae")
    bee = create(:genome, organism_id: 1_437_191, species: "Osmia bicornis bicornis", kingdom: nil)
    protist = create(:genome, organism_id: 484_906, species: "Babesia bovis", kingdom: nil,
                              phylum: "Apicomplexa", class_name: "Aconoidasida", order_name: "Piroplasmida",
                              family: "Babesiidae", genus: "Babesia")
    stray = create(:genome, organism_id: 999_999_999, kingdom: nil)
    ncbi = {
      7454 => hymenoptera.merge("family" => "Vespidae", "genus" => "Vespula", "species" => "Vespula vulgaris"),
      1_437_191 => hymenoptera.merge("family" => "Megachilidae", "genus" => "Osmia", "species" => "Osmia bicornis"),
      484_906 => { "phylum" => "Apicomplexa", "class" => "Aconoidasida", "order" => "Piroplasmida",
                   "family" => "Babesiidae", "genus" => "Babesia", "species" => "Babesia bovis" }
    }
    asked = nil

    changes, unknown = described_class.new([ wasp, bee, protist, stray ], fetch: ->(ids) { asked = ids; ncbi }).plan

    expect(asked).to eq([ 7454, 1_437_191, 484_906, 999_999_999 ])
    expect(unknown).to eq([ stray ])
    expect(changes.map(&:genome)).to eq([ wasp, bee ])
    expect(changes.first.columns).to eq(
      kingdom: "Metazoa", phylum: "Arthropoda", class_name: "Insecta", order_name: "Hymenoptera",
      family: "Vespidae", genus: "Vespula", species: "Vespula vulgaris"
    )
    # A subspecies name is a real species value, so only the ranks change.
    expect(changes.last.columns.keys).to eq(%i[kingdom phylum class_name order_name family genus])

    described_class.apply!(changes.first)

    expect(wasp.reload).to have_attributes(kingdom: "Metazoa", phylum: "Arthropoda", class_name: "Insecta",
                                           species: "Vespula vulgaris")
  end
end
