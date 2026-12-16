require "rails_helper"

RSpec.describe GenomeOtherNames do
  let(:pea) do
    create(:genome, species: "Lathyrus oleraceus", genome_name: "Lathyrus oleraceus",
                    common_name: "garden pea", organism_id: 3888)
  end
  let(:ncbi) do
    { 3888 => [ "Lathyrus oleraceus", "Pisum sativum", "Pisum sativum var. ponderosum", "garden pea", "pea", "peas", "Pea" ] }
  end

  it "keeps the names NCBI knows that the row does not already show, one per line" do
    changes = described_class.new([ pea ], fetch: ->(_ids) { ncbi }).changes

    expect(changes).to eq([ [ pea, "Pisum sativum\nPisum sativum var. ponderosum\npea\npeas" ] ])
  end

  it "makes the genome findable by them once applied" do
    described_class.new([ pea ], fetch: ->(_ids) { ncbi }).changes.each { |genome, value| described_class.apply!(genome, value) }

    expect(GenomeSearch.call("Pisum sativum")).to eq([ pea ])
    expect(pea.reload.other_names_list).to include("Pisum sativum", "peas")
  end

  it "leaves a genome alone when NCBI does not return its taxon or nothing would change" do
    stray = create(:genome, organism_id: 999_999_999)
    pea.update_column(:other_names, "Pisum sativum\nPisum sativum var. ponderosum\npea\npeas")

    expect(described_class.new([ pea, stray ], fetch: ->(_ids) { ncbi }).changes).to eq([])
  end

  it "skips genomes with no taxon, and clears names NCBI no longer lists" do
    untaxed = create(:genome, organism_id: nil)
    pea.update_column(:other_names, "an old name")

    changes = described_class.new([ pea, untaxed ], fetch: ->(_ids) { { 3888 => [ "garden pea" ] } }).changes

    expect(changes).to eq([ [ pea, nil ] ])
  end
end
