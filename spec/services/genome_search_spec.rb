require "rails_helper"

RSpec.describe GenomeSearch do
  def genome(species, common_name, **attributes)
    create(:genome, species: species, genome_name: species, common_name: common_name, **attributes)
  end

  def names(query, **options)
    described_class.call(query, **options).map { |found| found.common_name.presence || found.species }
  end

  before do
    genome("Lathyrus oleraceus", "garden pea", genus: "Lathyrus", family: "Fabaceae",
           other_names: "Pisum sativum\nPisum sativum var. ponderosum\npea\npeas")
    genome("Acyrthosiphon pisum", "pea aphid")
    genome("Cajanus cajan", "pigeon pea")
    genome("Prunus persica", "peach")
    genome("Cicer arietinum", "chickpea")
    genome("Clupea harengus", "Atlantic herring")
    genome("Homo sapiens", "human")
  end

  it "ranks a name that is the query, then whole words, then names it starts, then anything else" do
    # garden pea: NCBI also calls it "pea". pea aphid, pigeon pea: the whole word.
    # peach: a name starting with it. Clupea, chickpea: somewhere inside.
    expect(names("pea")).to eq([ "garden pea", "pea aphid", "pigeon pea", "peach", "Atlantic herring", "chickpea" ])
  end

  it "finds a genome by a former scientific name NCBI keeps as a synonym" do
    expect(names("Pisum sativum")).to eq([ "garden pea" ])
    expect(names("pisum")).to eq([ "garden pea", "pea aphid" ])
  end

  it "needs every word, in any order and any name or rank" do
    expect(names("sativum pea")).to eq([ "garden pea" ])
    expect(names("fabaceae pea")).to eq([ "garden pea" ])
    expect(names("pigeon aphid")).to eq([])
  end

  it "ignores case and repeated spaces, and takes LIKE and regex characters literally" do
    expect(names("  GARDEN   Pea ")).to eq([ "garden pea" ])
    expect(names("p%a")).to eq([])
    expect(names("pea(")).to eq([])
  end

  it "finds an accession" do
    human = Genome.find_by!(species: "Homo sapiens")

    expect(described_class.call(human.accession_number).first).to eq(human)
  end

  it "puts built genomes before others that match as well" do
    genome("Lathyrus sativus", "grass pea", status: "failed")

    expect(names("pea").first(4)).to eq([ "garden pea", "pea aphid", "pigeon pea", "grass pea" ])
  end

  it "leaves out retired genomes and queries under two characters" do
    genome("Pisum fulvum", "wild pea", status: GenomeSuppression::STATUS)

    expect(names("wild pea")).to eq([])
    expect(names("p")).to eq([])
  end

  it "returns at most the limit" do
    expect(names("pea", limit: 2)).to eq([ "garden pea", "pea aphid" ])
  end
end
