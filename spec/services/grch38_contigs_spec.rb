require "rails_helper"

RSpec.describe Grch38Contigs do
  describe ".accession_for" do
    it "resolves canonical chrN labels" do
      expect(described_class.accession_for("chr1")).to eq("NC_000001.11")
      expect(described_class.accession_for("chr22")).to eq("NC_000022.11")
    end

    it "resolves bare numbers and sex/mito aliases" do
      expect(described_class.accession_for("1")).to eq("NC_000001.11")
      expect(described_class.accession_for("X")).to eq("NC_000023.11")
      expect(described_class.accession_for("Y")).to eq("NC_000024.10")
      expect(described_class.accession_for("MT")).to eq("NC_012920.1")
      expect(described_class.accession_for("M")).to eq("NC_012920.1")
    end

    it "passes an already-canonical RefSeq accession through" do
      expect(described_class.accession_for("NC_000001.11")).to eq("NC_000001.11")
    end

    it "returns nil for an unrecognized contig" do
      expect(described_class.accession_for("chrBanana")).to be_nil
      expect(described_class.accession_for("scaffold_42")).to be_nil
    end
  end

  describe ".canonical_label" do
    it "normalizes accession and alias forms back to chrN" do
      expect(described_class.canonical_label("NC_000023.11")).to eq("chrX")
      expect(described_class.canonical_label("1")).to eq("chr1")
      expect(described_class.canonical_label("MT")).to eq("chrM")
    end
  end
end
