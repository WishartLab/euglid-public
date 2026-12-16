require "rails_helper"

RSpec.describe ReferenceGenomeSummary do
  it "serializes persisted reference metadata and identifies animal sex/MT chromosomes" do
    genome = create(
      :genome,
      accession_number: "GCF_ANIMAL.1",
      genome_name: "Canis lupus familiaris",
      common_name: "dog",
      species: "Canis lupus familiaris",
      kingdom: "Metazoa",
      sequence_length: "2410976875",
      chromosome_count: 40
    )
    genome.update_column(:genes, 31_234)
    job = Job.create!(
      job_type: :file,
      status: :running,
      result_accession: genome.accession_number,
      match_candidates: [ { "accession" => genome.accession_number,
                            "above_threshold" => false } ],
      reference_details: { "chromosome_names" => %w[1 2 X Y MT] }
    )

    expect(described_class.for_job(job)).to include(
      "accession" => "GCF_ANIMAL.1",
      "common_name" => "dog",
      "scientific_name" => "Canis lupus familiaris",
      "genome_name" => "Canis lupus familiaris",
      "sequence_length" => 2_410_976_875,
      "chromosome_count" => 40,
      "gene_count" => 31_234,
      "weak_match" => true,
      "sex_chromosomes" => %w[X Y],
      "mitochondrial_chromosomes" => [ "MT" ]
    )
  end

  it "does not mislabel a fungal Roman-numeral chromosome X as a sex chromosome" do
    genome = create(:genome, accession_number: "GCF_FUNGUS.1", kingdom: "Fungi")
    job = Job.create!(
      job_type: :file,
      status: :running,
      result_accession: genome.accession_number,
      reference_details: { "chromosome_names" => %w[I II X MT] }
    )

    summary = described_class.for_job(job)
    expect(summary["sex_chromosomes"]).to eq([])
    expect(summary["mitochondrial_chromosomes"]).to eq([ "MT" ])
  end
end
