require "rails_helper"

RSpec.describe RegulatoryData::SourceCatalog do
  describe ".keys_for_taxid" do
    it "maps a human taxid to the human source" do
      expect(described_class.keys_for_taxid(9606)).to eq([ "human" ])
    end

    it "maps both the yeast species and the S288C strain taxid to yeast" do
      expect(described_class.keys_for_taxid(4932)).to eq([ "yeast" ])
      expect(described_class.keys_for_taxid(559292)).to eq([ "yeast" ])
    end

    it "maps garden pea (Lathyrus oleraceus, formerly Pisum sativum) to the pea source" do
      expect(described_class.keys_for_taxid(3888)).to eq([ "pea" ])
      expect(described_class.organism_key_for("pea_atlas", "pea")).to eq("pea")
    end

    it "maps zebrafish to its TFLink large-scale source" do
      expect(described_class.keys_for_taxid(7955)).to eq([ "zebrafish" ])
      expect(described_class.organism_key_for("tflink_ls", "zebrafish")).to eq("zebrafish")
    end

    it "returns nothing for an unknown taxid" do
      expect(described_class.keys_for_taxid(999_999)).to be_empty
    end

    it "returns nothing for a blank taxid" do
      expect(described_class.keys_for_taxid(nil)).to be_empty
    end
  end

  describe ".organism_key_for" do
    it "uses the filename for tflink/trrust" do
      expect(described_class.organism_key_for("tflink", "human")).to eq("human")
      expect(described_class.organism_key_for("trrust", "mouse")).to eq("mouse")
    end

    it "always treats yeastract files as yeast regardless of filename" do
      expect(described_class.organism_key_for("yeastract", "RegulationTwoColumnTable_Documented_2024")).to eq("yeast")
    end
  end

  describe ".key_matches_taxid?" do
    it "is true when the taxid belongs to the key" do
      expect(described_class.key_matches_taxid?("yeast", 559292)).to be(true)
    end

    it "is false for a cross-species mismatch" do
      expect(described_class.key_matches_taxid?("human", 559292)).to be(false)
    end

    it "is false for a blank taxid" do
      expect(described_class.key_matches_taxid?("human", nil)).to be(false)
    end
  end
end
