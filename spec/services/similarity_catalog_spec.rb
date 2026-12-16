require "rails_helper"

RSpec.describe SimilarityCatalog do
  let(:genome) { create(:genome) }
  let!(:chromosome) { create(:chromosome, genome: genome, chr_accession: "chr1", sequence_length: 10_000) }

  def catalog
    Tempfile.create([ "similarity-catalog", ".json" ]) do |file|
      described_class.export(genome, file.path)
      JSON.parse(File.read(file.path)).fetch("proteins")
    end
  end

  it "exports exact transcript accessions, local coordinates, strand, and sequence lengths" do
    create(:gene, genome: genome, protein_accession: "NP_1.2", protein_sequence: "M" * 100,
      chromosome_accession: "chr1")
    create(:transcript, :single_exon, :minus_strand, genome: genome,
      chromosome_accession: "chr1", protein_accession: "NP_1.2")
    expect(catalog.fetch("NP_1.2")).to include("start" => 1000, "stop" => 2000,
      "contig" => "chr1", "length" => 100, "strand" => -1, "representative" => true)
  end

  it "marks proteins shared by distinct transcript loci ambiguous" do
    2.times do
      create(:transcript, :single_exon, genome: genome,
        chromosome_accession: "chr1", protein_accession: "NP_shared.1")
    end
    expect(catalog.fetch("NP_shared.1")["ambiguous"]).to be(true)
  end

  it "also detects ambiguous legacy mappings without transcript enrichment" do
    2.times do
      create(:gene, genome: genome, chromosome_accession: "chr1", protein_accession: "NP_shared.1")
    end
    expect(catalog.fetch("NP_shared.1")["ambiguous"]).to be(true)
  end

  it "rejects a catalog without valid mapped proteins" do
    create(:gene, genome: genome, chromosome_accession: "unmapped", protein_accession: "NP_1.2")
    expect { catalog }.to raise_error(/No mapped proteins/)
  end
end
