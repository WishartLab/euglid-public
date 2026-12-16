require "rails_helper"

RSpec.describe ReferenceGenomeJob do
  let(:genome) { create(:genome, status: "processing") }
  let(:job) do
    Job.create!(job_type: :reference, status: :queued, reference_accession: genome.accession_number)
  end

  context "when the bioservice refuses the build (skipped)" do
    let(:result) do
      {
        "success" => false,
        "skipped" => true,
        "error"   => "Skipped: assembly level 'Scaffold' is not Chromosome or Complete Genome"
      }
    end

    before { allow(BioServiceClient).to receive(:post).and_return(result) }

    it "cancels the job and marks the genome ineligible without persisting or enriching" do
      expect(PipelineResultPersister).not_to receive(:new)
      expect(RegulatoryEnrichmentJob).not_to receive(:perform_async)

      described_class.new.perform(job.job_id)

      expect(job.reload.status).to eq("cancelled")
      expect(genome.reload.status).to eq("ineligible")
      expect(genome.message).to eq(result["error"])
    end
  end

  context "when the build succeeds" do
    before do
      allow(BioServiceClient).to receive(:post).and_return("success" => true, "accession" => genome.accession_number)
      allow(PipelineResultPersister).to receive(:new).and_return(instance_double(PipelineResultPersister, persist!: genome))
    end

    it "completes the job and queues regulatory enrichment and the genome's other names" do
      expect(RegulatoryEnrichmentJob).to receive(:perform_async).with(genome.id)
      expect(GenomeOtherNamesJob).to receive(:perform_async).with(genome.id)

      described_class.new.perform(job.job_id)

      expect(job.reload.status).to eq("completed")
    end
  end

  context "when the bioservice reports a genuine failure" do
    before do
      allow(BioServiceClient).to receive(:post)
        .and_return("success" => false, "error" => "boom")
    end

    it "marks the job failed and leaves the genome untouched" do
      described_class.new.perform(job.job_id)

      expect(job.reload.status).to eq("failed")
      expect(genome.reload.status).to eq("processing")
    end
  end
end
