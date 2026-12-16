require "rails_helper"

RSpec.describe UnmadeLipids do
  it "finds lipid species with a chain of 16 or more carbons and two or more double bonds" do
    expect(described_class.polyunsaturated?("DG(16:1(9Z)/22:6(4Z,7Z,10Z,13Z,16Z,19Z)/0:0)")).to be(true)
    expect(described_class.polyunsaturated?("PC(18:2(9Z,12Z)/16:0)")).to be(true)
    expect(described_class.polyunsaturated?("DG(18:0/20:4(8Z,11Z,14Z,17Z)/0:0)")).to be(true)
  end

  it "keeps the chains yeast makes, and anything that is not a lipid species" do
    expect(described_class.polyunsaturated?("DG(16:0/18:1(9Z)/0:0)")).to be(false)
    expect(described_class.polyunsaturated?("PE(16:1(9Z)/18:1(9Z))")).to be(false)
    expect(described_class.polyunsaturated?("TG(14:0/16:0/18:0)")).to be(false)
    expect(described_class.polyunsaturated?("Ergosterol")).to be(false)
    expect(described_class.polyunsaturated?("Linoleic acid 18:2")).to be(false)
    expect(described_class.polyunsaturated?(nil)).to be(false)
  end

  it "reads a name that gives the chains' total as a total" do
    # HMDB0000593, dioleoyl-PC: two 18:1 chains.
    expect(described_class.polyunsaturated?("PC(36:2)")).to be(false)
    expect(described_class.polyunsaturated?("TG(54:3)")).to be(false)
    expect(described_class.polyunsaturated?("PC(36:3)")).to be(true)
    expect(described_class.polyunsaturated?("TG(54:4)")).to be(true)
    expect(described_class.polyunsaturated?("LysoPC(18:2)")).to be(true)
    expect(described_class.polyunsaturated?("LysoPC(18:2/0:0)")).to be(true)
  end

  it "applies to baker's yeast only" do
    expect(described_class.applies_to?(Genome.new(species: "Saccharomyces cerevisiae"))).to be(true)
    expect(described_class.applies_to?(Genome.new(species: "Candida albicans"))).to be(false)
  end
end
