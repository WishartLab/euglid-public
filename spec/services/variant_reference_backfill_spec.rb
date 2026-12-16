require "rails_helper"

RSpec.describe VariantReferenceBackfill do
  def genome(accession, length:, **attributes)
    create(:genome, accession_number: accession, sequence_length: length.to_s, **attributes)
  end

  def bundle(genome, status, digest: nil)
    genome.variant_reference_bundles.create!(assembly_accession: genome.accession_number, annotation_release: "r",
                                             status: status, digest: digest, preparation: { "source" => "ncbi" })
  end

  it "lists complete non-human genomes without a bundle, asked-for first, then smallest first" do
    large = genome("GCF_000000001.1", length: 3_000_000_000)
    small = genome("GCF_000000002.1", length: 12_000_000)
    asked = genome("GCF_000000003.1", length: 800_000_000)
    VariantReferenceRequest.create!(genome: asked, status: "requested", request_count: 3,
                                    first_requested_at: 1.day.ago, last_requested_at: 1.hour.ago)
    genome("GCF_000000004.1", length: 5, status: "processing")
    genome(Grch38Contigs::ASSEMBLY_ACCESSION, length: 3_100_000_000, organism_id: 9606)
    genome("GCF_000000005.1", length: 1_000, genome_name: "Homo sapiens (Han Chinese)")

    candidates = described_class.candidates
    expect(candidates.map(&:accession)).to eq([ asked, small, large ].map(&:accession_number))
    expect(candidates.map(&:known_variants)).to all(eq("eva"))
    expect(candidates.first.requests).to eq(3)
    expect(described_class.candidates(eva: false).map(&:known_variants)).to all(be_nil)
  end

  it "skips ready, building, retired and (unless asked) failed bundles" do
    ready = genome("GCF_000000011.1", length: 10)
    bundle(ready, "failed")
    bundle(ready, "ready", digest: "a" * 64)
    building = genome("GCF_000000012.1", length: 10)
    bundle(building, "building")
    retired = genome("GCF_000000013.1", length: 10)
    bundle(retired, "retired", digest: "b" * 64)
    failed = genome("GCF_000000014.1", length: 10)
    bundle(failed, "failed")

    expect(described_class.candidates.map(&:accession)).to be_empty
    expect(described_class.candidates(retry_failed: true).map(&:accession)).to eq([ failed.accession_number ])
  end

  it "narrows by accession and by sequence length" do
    genome("GCF_000000021.1", length: 1_000_000_000)
    genome("GCF_000000022.1", length: 5_000_000_000)
    genome("GCF_000000023.1", length: nil)

    expect(described_class.candidates(max_bp: 3_000_000_000).map(&:accession)).to eq([ "GCF_000000021.1" ])
    expect(described_class.candidates(min_bp: 3_000_000_000).map(&:accession)).to eq([ "GCF_000000022.1" ])
    expect(described_class.candidates(only: [ "GCF_000000023.1" ]).map(&:accession)).to eq([ "GCF_000000023.1" ])
  end
end
