require "rails_helper"

RSpec.describe Chromosome do
  let(:genome) { create(:genome) }

  describe "#display_name" do
    it "is the sequence-report name once recorded, the accession until then" do
      unnamed = create(:chromosome, genome: genome, chr_accession: "NC_001133.9")
      named   = create(:chromosome, genome: genome, chr_accession: "NC_001134.8", name: "II")
      expect(unnamed.display_name).to eq("NC_001133.9")
      expect(named.display_name).to eq("II")
      expect(create(:chromosome, genome: genome, name: "").display_name).to start_with("NC_")
    end
  end

  describe "organelles" do
    let!(:nuclear)   { create(:chromosome, genome: genome, name: "I",  molecule_type: "Chromosome") }
    let!(:mito)      { create(:chromosome, genome: genome, name: "MT", molecule_type: "Mitochondrion") }
    let!(:plastid)   { create(:chromosome, genome: genome, name: "Pltd", molecule_type: "Chloroplast") }
    let!(:unknown)   { create(:chromosome, genome: genome, molecule_type: nil) }
    let!(:linkage)   { create(:chromosome, genome: genome, name: "LG1", molecule_type: "Linkage Group") }

    it "classifies by molecule type and treats unrecorded contigs as nuclear" do
      expect(mito).to be_organelle
      expect(plastid).to be_organelle
      expect(nuclear).not_to be_organelle
      expect(unknown).not_to be_organelle
      expect(linkage).not_to be_organelle
      expect(genome.chromosomes.organelles).to contain_exactly(mito, plastid)
      expect(genome.chromosomes.nuclear).to contain_exactly(nuclear, unknown, linkage)
    end
  end

  describe "#as_contig" do
    it "keys on the accession and carries the display fields" do
      c = create(:chromosome, genome: genome, chr_accession: "NC_001224.1", name: "MT", ucsc_name: "chrM",
                              genbank_accession: "KP263414.1",
                              molecule_type: "Mitochondrion", role: "assembled-molecule",
                              assembly_unit: "non-nuclear", sequence_length: 85_779)
      expect(c.as_contig).to eq(
        id: "NC_001224.1", name: "MT", ucsc_name: "chrM", genbank_accession: "KP263414.1",
        molecule_type: "Mitochondrion", role: "assembled-molecule", assembly_unit: "non-nuclear", length: 85_779
      )
    end
  end

  describe "Genome#assembly_metadata? / #chromosome_names?" do
    it "distinguishes never-fetched from fetched-but-empty, and unnamed contigs" do
      expect(genome).not_to be_assembly_metadata
      genome.update!(assembly_stats: {})
      expect(genome).to be_assembly_metadata

      expect(genome).not_to be_chromosome_names # no contigs at all
      a = create(:chromosome, genome: genome, name: "I")
      expect(genome).to be_chromosome_names
      create(:chromosome, genome: genome, name: nil)
      expect(genome.reload).not_to be_chromosome_names
      expect(a.reload.name).to eq("I")
    end
  end
end
