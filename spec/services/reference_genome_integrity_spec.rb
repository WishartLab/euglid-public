require "rails_helper"

RSpec.describe ReferenceGenomeIntegrity do
  let(:manifest) do
    { "schema_version" => 1, "sequences" => [
      { "accession" => "NC_1.1", "aliases" => [ "NC_1.1", "CM_1.1" ], "length" => 100, "molecule_type" => "Chromosome" },
      { "accession" => "NC_MT.1", "aliases" => [ "NC_MT.1" ], "length" => 20, "molecule_type" => "Mitochondrion" }
    ] }
  end
  let(:genome) { create(:genome, assembly_info: { "reference_sequences" => manifest }) }
  let(:checker) { described_class.new(genome) }

  it "detects a mitochondrial-only build marked complete" do
    create(:chromosome, genome: genome, chr_accession: "NC_MT.1", sequence_length: 20, molecule_type: "Mitochondrion")
    expect(checker.audit).to include("reference_integrity" => "failed", "expected_nuclear_chromosomes" => 1,
                                    "nuclear_chromosome_rows" => 0, "expected_placed_length" => 120)
    expect { checker.validate_database! }.to raise_error(described_class::Invalid, /missing 1 assembled/)
  end

  it "accepts explicit aliases and requires exact molecule lengths" do
    expect(checker.validate_sequences!([ [ "CM_1.1", 100 ], [ "NC_MT.1", 20 ] ], "test")).to be(true)
    expect { checker.validate_sequences!([ [ "CM_1.1", 99 ], [ "NC_MT.1", 20 ] ], "test") }.to raise_error(described_class::Invalid, /length differs/)
    expect { checker.validate_sequences!([ [ "NC_1.1", 100 ], [ "CM_1.1", 100 ] ], "test") }.to raise_error(described_class::Invalid, /duplicate/)
  end

  it "does not verify a modern reference whose retained map or FASTA index is missing" do
    create(:chromosome, genome: genome, chr_accession: "NC_1.1", sequence_length: 100, molecule_type: "Chromosome")
    create(:chromosome, genome: genome, chr_accession: "NC_MT.1", sequence_length: 20, molecule_type: "Mitochondrion")
    expect(checker.audit["reference_integrity"]).to eq("verified")
    expect(checker.audit(check_artifacts: true)).to include("reference_integrity" => "failed")
  end

  it "checks legacy nuclear counts without mistaking organelles or unplaced scaffolds for chromosomes" do
    genome.update!(assembly_info: {}, assembly_stats: { "total_number_of_chromosomes" => 2, "total_sequence_length" => 1000 })
    create(:chromosome, genome: genome, chr_accession: "NC_1.1", sequence_length: 100, molecule_type: "Chromosome")
    create(:chromosome, genome: genome, chr_accession: "NC_MT.1", sequence_length: 20, molecule_type: "Mitochondrion")
    expect(checker.audit["reference_integrity"]).to eq("failed")
    genome.update!(assembly_stats: { "total_number_of_chromosomes" => 1, "total_sequence_length" => 1000 })
    expect(described_class.new(genome).audit["reference_integrity"]).to eq("unknown")
  end
end
