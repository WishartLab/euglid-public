require "rails_helper"

RSpec.describe TaxonGroups do
  # Ranks as production holds them (genomes.kingdom ... genus); the lineage
  # string is empty on every complete genome there (2026-12-09).
  def placed(**ranks)
    genome = build(:genome, kingdom: nil, phylum: nil, class_name: nil, order_name: nil, family: nil, genus: nil,
                            species: "Test species", taxonomic_lineage: nil, organism_id: 1, **ranks)
    described_class.for(genome)
  end

  it "places a primate with the vertebrates, with its own names and none of a plant's" do
    placement = placed(kingdom: "Metazoa", phylum: "Chordata", class_name: "Mammalia", order_name: "Primates",
                       family: "Cercopithecidae", genus: "Macaca", organism_id: 9544)
    expect(placement.group).to eq("vertebrates")
    expect(placement.label).to eq("Vertebrates")
    expect(placement.names).to include("Primates", "Mammalia", "Vertebrata")
    expect(placement.names).not_to include("Magnoliopsida", "Brassicales", "Embryophyta")
    expect(placement.outline).to eq("Chordata, Mammalia, Primates")
    expect(placement.taxon_id).to eq(9544)
    expect(placement.basis).to eq("NCBI ranks")
  end

  it "places Arabidopsis with the land plants, a flowering plant in Brassicales" do
    placement = placed(kingdom: "Viridiplantae", phylum: "Streptophyta", class_name: "Magnoliopsida",
                       order_name: "Brassicales", family: "Brassicaceae", genus: "Arabidopsis")
    expect(placement.group).to eq("land_plants")
    expect(placement.names).to include("Magnoliopsida", "Brassicales", "Embryophyta")
  end

  it "keeps green and charophyte algae out of the land plants" do
    expect(placed(kingdom: "Viridiplantae", phylum: "Chlorophyta", class_name: "Chlorophyceae").group).to eq("green_algae")
    expect(placed(kingdom: "Viridiplantae", phylum: "Streptophyta", class_name: "Zygnemophyceae").group).to eq("green_algae")
  end

  it "places a red alga and an apicomplexan with the protists, not the plants" do
    red = placed(phylum: "Rhodophyta", class_name: "Cyanidiophyceae")
    expect(red.group).to eq("protists")
    expect(red.names).not_to include("Viridiplantae", "Embryophyta")
    expect(placed(phylum: "Apicomplexa", class_name: "Aconoidasida", genus: "Plasmodium").group).to eq("protists")
  end

  it "counts tunicates and lancelets as invertebrates, and a classless chordate (turtles) as a vertebrate" do
    expect(placed(kingdom: "Metazoa", phylum: "Chordata", class_name: "Ascidiacea").group).to eq("invertebrate_animals")
    expect(placed(kingdom: "Metazoa", phylum: "Chordata", class_name: "Leptocardii").group).to eq("invertebrate_animals")
    expect(placed(kingdom: "Metazoa", phylum: "Chordata", order_name: "Testudines").group).to eq("vertebrates")
    expect(placed(kingdom: "Metazoa", phylum: "Arthropoda", class_name: "Insecta").group).to eq("invertebrate_animals")
    expect(placed(kingdom: "Fungi", phylum: "Ascomycota").group).to eq("fungi")
  end

  it "reads a row whose ranks the old import shifted one place" do
    placement = placed(phylum: "Metazoa", class_name: "Chordata", order_name: "Mammalia", family: "Primates")
    expect(placement.group).to eq("vertebrates")
    expect(placement.outline).to eq("Chordata, Mammalia, Primates")
  end

  it "leaves a genome unplaced, saying why, when its ranks cannot decide" do
    nothing = placed
    expect(nothing.placed?).to be(false)
    expect(nothing.label).to eq("Unplaced")
    expect(nothing.reason).to eq("Test species's NCBI lineage is not recorded")
    expect(placed(kingdom: "Metazoa").reason).to match(/no phylum, so whether it is a vertebrate is not known/)
    expect(placed(kingdom: "Viridiplantae").reason).to match(/no phylum, so whether it is a land plant is not known/)
  end

  it "prefers the full lineage string when the genome has one" do
    genome = build(:genome, kingdom: nil, phylum: nil, species: "Arabidopsis thaliana",
                            taxonomic_lineage: "cellular organisms, Eukaryota, Viridiplantae, Streptophyta, Embryophyta, " \
                                               "Tracheophyta, Spermatophyta, Magnoliopsida, eudicotyledons, Brassicales")
    placement = described_class.for(genome)
    expect(placement.group).to eq("land_plants")
    expect(placement.basis).to eq("NCBI lineage")
    expect(placement.names).to include("eudicotyledons", "Brassicales")
    expect(described_class.for(build(:genome, kingdom: nil, taxonomic_lineage: "cellular organisms, Eukaryota, Rhodophyta")).group)
      .to eq("protists")
  end
end
