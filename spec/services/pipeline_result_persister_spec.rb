require "rails_helper"

# Covers the persister's inline path (file_annotation / vcf results that embed
# their payload directly in the HTTP response). The reference-genome artifact
# path is covered by PipelineArtifactIngester specs.
#
# Focus: a genome row is marked status="complete" only *after* its chromosomes
# and genes have persisted, so a mid-persist crash leaves a non-complete row
# that the bulk `annotate_incomplete` task will re-pick.
RSpec.describe PipelineResultPersister do
  it "marks status complete after persisting an inline result" do
    result = { "accession" => "GCF_INLINE.1",
               "genome" => { "accession_number" => "GCF_INLINE.1", "species" => "Test sp." } }

    genome = described_class.new(result).persist!

    expect(genome.reload.status).to eq("complete")
  end

  it "does not mark complete when persistence fails partway" do
    result = { "accession"    => "GCF_PARTIAL.1",
               "genome"       => { "accession_number" => "GCF_PARTIAL.1" },
               "chromosomes"  => [ { "chr_accession" => "NC_PARTIAL.1" } ] }
    persister = described_class.new(result)
    allow(persister).to receive(:upsert_chromosomes!).and_raise(ActiveRecord::RecordNotUnique, "boom")

    expect { persister.persist! }.to raise_error(ActiveRecord::RecordNotUnique)

    genome = Genome.find_by(accession_number: "GCF_PARTIAL.1")
    expect(genome).to be_present           # genome row committed before the crash
    expect(genome.status).not_to eq("complete")
  end

  it "retires the older assembly waiting on the genome it completes" do
    result = { "accession" => "GCF_053813885.1",
               "genome" => { "accession_number" => "GCF_053813885.1" } }
    allow(GenomeSuppression).to receive(:retire_superseded_by)

    genome = described_class.new(result).persist!

    expect(GenomeSuppression).to have_received(:retire_superseded_by).with(genome)
  end
end
