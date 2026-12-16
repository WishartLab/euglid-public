require "rails_helper"

RSpec.describe HelixerLineage do
  def genome(**attributes)
    Genome.new(accession_number: "GCF_000000001.1", species: "Some species", **attributes)
  end

  describe "from the full NCBI lineage" do
    {
      "cellular organisms, Eukaryota, Opisthokonta, Fungi, Dikarya, Ascomycota, Saccharomycetes" => "fungi",
      "cellular organisms, Eukaryota, Viridiplantae, Streptophyta, Streptophytina, Embryophyta, Tracheophyta" => "land_plant",
      "cellular organisms, Eukaryota, Opisthokonta, Metazoa, Eumetazoa, Bilateria, Deuterostomia, Chordata, Craniata, " \
      "Vertebrata, Euteleostomi, Mammalia" => "vertebrate",
      "cellular organisms, Eukaryota, Opisthokonta, Metazoa, Ecdysozoa, Arthropoda, Insecta, Diptera" => "invertebrate",
      # A tunicate is a chordate, not a vertebrate.
      "cellular organisms, Eukaryota, Opisthokonta, Metazoa, Deuterostomia, Chordata, Tunicata, Ascidiacea" => "invertebrate"
    }.each do |lineage, model|
      it "chooses #{model} for #{lineage.split(', ').last}" do
        choice = described_class.for(genome(taxonomic_lineage: lineage))
        expect(choice.model).to eq(model)
        expect(choice).to be_supported
        expect(choice.basis).to include("Some species", "by its NCBI lineage")
      end
    end

    it "reports a protist as unavailable, with the reason" do
      choice = described_class.for(genome(species: "Plasmodium falciparum",
        taxonomic_lineage: "cellular organisms, Eukaryota, Sar, Alveolata, Apicomplexa, Aconoidasida, Haemosporida"))
      expect(choice).not_to be_supported
      expect(choice.reason).to eq("Helixer has models for fungi, land plants, vertebrates and other animals only; " \
                                  "Plasmodium falciparum is in Apicomplexa, Aconoidasida, Haemosporida")
    end

    it "reports a green alga as unavailable" do
      choice = described_class.for(genome(taxonomic_lineage: "cellular organisms, Eukaryota, Viridiplantae, Chlorophyta"))
      expect(choice.model).to be_nil
    end
  end

  describe "from the NCBI ranks when no lineage is recorded" do
    it "reads fungi, land plants, vertebrates and other animals" do
      expect(described_class.for(genome(kingdom: "Fungi", phylum: "Ascomycota")).model).to eq("fungi")
      expect(described_class.for(genome(kingdom: "Viridiplantae", phylum: "Streptophyta",
                                        class_name: "Magnoliopsida")).model).to eq("land_plant")
      expect(described_class.for(genome(kingdom: "Metazoa", phylum: "Chordata", class_name: "Aves")).model)
        .to eq("vertebrate")
      expect(described_class.for(genome(kingdom: "Metazoa", phylum: "Nematoda", class_name: "Chromadorea")).model)
        .to eq("invertebrate")
    end

    it "takes a chordate without a class (NCBI gives turtles none) as a vertebrate" do
      choice = described_class.for(genome(kingdom: "Metazoa", phylum: "Chordata"))
      expect(choice.model).to eq("vertebrate")
      expect(choice.basis).to include("by its NCBI ranks")
    end

    it "takes tunicates and lancelets as invertebrates" do
      %w[Ascidiacea Appendicularia Leptocardii].each do |klass|
        expect(described_class.for(genome(kingdom: "Metazoa", phylum: "Chordata", class_name: klass)).model)
          .to eq("invertebrate")
      end
    end

    it "keeps charophyte algae out of the land-plant model" do
      choice = described_class.for(genome(kingdom: "Viridiplantae", phylum: "Streptophyta", class_name: "Zygnemophyceae"))
      expect(choice.model).to be_nil
    end

    it "reads a row the old import shifted one column along" do
      shifted = genome(kingdom: nil, phylum: "Metazoa", class_name: "Chordata", order_name: "Mammalia")
      expect(described_class.for(shifted).model).to eq("vertebrate")
      expect(described_class.for(genome(phylum: "Fungi", class_name: "Basidiomycota")).model).to eq("fungi")
    end

    it "refuses to guess an animal whose phylum is not recorded" do
      choice = described_class.for(genome(kingdom: "Metazoa"))
      expect(choice.model).to be_nil
      expect(choice.reason).to include("whether it is a vertebrate is not known")
    end

    it "says when no lineage at all is recorded" do
      expect(described_class.for(genome).reason).to include("NCBI lineage is not recorded")
      expect(described_class.for(nil).reason).to include("No reference genome")
    end
  end
end
