require "rails_helper"

RSpec.describe NcbiTaxonomy do
  it "maps each recognised taxon to its ranks and leaves unrecognised ids out" do
    reports = [
      { "errors" => [ { "reason" => "not a recognized NCBI Taxonomy name", "invalid_identifiers" => [ "999999999" ] } ] },
      { "taxonomy" => { "tax_id" => 484_906, "classification" => {
        "domain"  => { "name" => "Eukaryota", "id" => 2759 },
        "phylum"  => { "name" => "Apicomplexa", "id" => 5794 },
        "species" => { "name" => "Babesia bovis", "id" => 5865 }
      } } }
    ]
    allow(described_class).to receive(:fetch_reports).and_return(reports)

    found = described_class.classifications([ 484_906, 999_999_999, 484_906, nil ], api_key: nil)

    # Babesia has no kingdom at NCBI, and the domain is not a genome column.
    expect(found).to eq(484_906 => { "phylum" => "Apicomplexa", "species" => "Babesia bovis" })
    expect(described_class).to have_received(:fetch_reports).with([ 484_906, 999_999_999 ], nil).once
  end

  it "asks for at most a hundred taxa per request" do
    allow(described_class).to receive(:fetch_reports).and_return([])

    described_class.classifications((1..250).to_a, api_key: "key")

    expect(described_class).to have_received(:fetch_reports).exactly(3).times
  end

  it "collects the names NCBI knows each taxon by from the name report" do
    report = { "taxonomy" => {
      "tax_id" => "3888",
      "rank" => "SPECIES",
      "current_scientific_name" => {
        "name" => "Lathyrus oleraceus",
        "homotypic_synonyms" => [ { "name" => "Pisum sativum", "authority" => "L., 1753" } ],
        "heterotypic_synonyms" => [ { "name" => "Pisum sativum var. ponderosum" } ],
        "basionym" => { "name" => "Pisum oleraceum" },
        "informal_names" => [ "L. oleraceus" ]
      },
      "curator_common_name" => "garden pea",
      "other_common_names" => [ "pea", "peas", " pea " ]
    } }
    allow(described_class).to receive(:fetch_reports).and_return([ report ])

    names = described_class.names([ 3888 ], api_key: nil)

    expect(names).to eq(3888 => [ "Lathyrus oleraceus", "Pisum sativum", "Pisum sativum var. ponderosum",
                                  "Pisum oleraceum", "L. oleraceus", "garden pea", "pea", "peas" ])
    expect(described_class).to have_received(:fetch_reports).with([ 3888 ], nil, described_class::NAMES_ENDPOINT)
  end

  it "gives a taxon filed below species its species' names too" do
    strain = { "taxonomy" => { "tax_id" => "559292", "rank" => "STRAIN",
                               "current_scientific_name" => { "name" => "Saccharomyces cerevisiae S288C" } } }
    species = { "taxonomy" => { "tax_id" => "4932", "rank" => "SPECIES",
                                "current_scientific_name" => { "name" => "Saccharomyces cerevisiae",
                                                               "heterotypic_synonyms" => [ { "name" => "Candida robusta" } ] },
                                "curator_common_name" => "brewer's yeast", "other_common_names" => [ "baker's yeast" ] } }
    classification = { "taxonomy" => { "tax_id" => 559_292, "classification" => {
      "species" => { "name" => "Saccharomyces cerevisiae", "id" => 4932 }
    } } }
    allow(described_class).to receive(:fetch_reports) do |ids, _key, endpoint = described_class::ENDPOINT|
      if endpoint == described_class::ENDPOINT then [ classification ]
      elsif ids == [ 559_292 ] then [ strain ]
      else [ species ]
      end
    end

    names = described_class.names([ 559_292 ], api_key: nil)

    expect(names).to eq(559_292 => [ "Saccharomyces cerevisiae S288C", "Saccharomyces cerevisiae",
                                     "Candida robusta", "brewer's yeast", "baker's yeast" ])
    expect(described_class).to have_received(:fetch_reports).with([ 4932 ], nil, described_class::NAMES_ENDPOINT)
  end
end

