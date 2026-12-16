require "rails_helper"

RSpec.describe JobResultFinalizer do
  it "on a Track-A match: sets similarity + pending, queues the comparison, persists no genome" do
    job = Job.create!(job_type: :file, status: :running,
                      genome_file_path: "/data/uploads/job_x/up.fna")
    result = { "success" => true, "accession" => "GCF_000146045.2",
               "similarity_score" => 0.71, "genome" => nil }

    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id)
    expect(PipelineResultPersister).not_to receive(:new)

    expect { described_class.new(job, result).finalize! }.not_to change(Genome, :count)

    job.reload
    expect(job.status).to eq("running")
    expect(job.progress).to eq(60)
    expect(job.completed_at).to be_nil
    expect(job.result_accession).to eq("GCF_000146045.2")
    expect(job.similarity_score).to eq(0.71)
    expect(job.comparison_status).to eq("pending")
  end

  it "does not queue a comparison for a de novo genome result" do
    job = Job.create!(job_type: :file, status: :running,
                      genome_file_path: "/data/uploads/job_y/up.fna")
    result = { "success" => true, "accession" => "user_#{job.job_id}",
               "genome" => { "accession_number" => "user_#{job.job_id}" } }

    # genome present -> persistence runs; stub it so we don't need a full payload.
    allow(PipelineResultPersister).to receive(:new).and_return(instance_double(PipelineResultPersister, persist!: nil))
    expect(ReferenceComparisonJob).not_to receive(:perform_async)

    described_class.new(job, result).finalize!

    expect(job.reload.status).to eq("completed")
    expect(job.comparison_status).to eq("none")
  end

  it "marks the job failed on an unsuccessful result" do
    job = Job.create!(job_type: :file, status: :running)
    described_class.new(job, { "success" => false, "error" => "boom" }).finalize!
    expect(job.reload.status).to eq("failed")
    expect(job.error_message).to eq("boom")
  end

  # Version skew: during a deploy an older bioservice ignores the `precheck`
  # flag and answers a browser job with an ordinary match. It is selected
  # through ReferenceSelection, so the job's state still leaves "scanning".
  context "when a browser job's result arrives as a plain match" do
    let!(:reference) { Genome.create!(accession_number: "GCF_000146045.2", status: "complete") }
    let(:job) do
      Job.create!(job_type: :file, status: :running,
                  precheck_state: Job::PRECHECK_SCANNING,
                  genome_file_path: "/data/uploads/job_z/up.fna")
    end
    let(:result) do
      { "success" => true, "accession" => "GCF_000146045.2",
        "similarity_score" => 0.82, "genome" => nil }
    end

    it "selects the match and starts its comparison" do
      expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id)

      described_class.new(job, result).finalize!

      job.reload
      expect(job.precheck_state).to eq(Job::PRECHECK_AUTO_SELECTED)
      expect(job.status).to eq("running")
      expect(job.result_accession).to eq("GCF_000146045.2")
    end

    it "records the match it did get as a single candidate" do
      allow(ReferenceComparisonJob).to receive(:perform_async)
      described_class.new(job, result).finalize!

      candidates = job.reload.match_candidates
      expect(candidates.length).to eq(1)
      expect(candidates.first).to include("accession" => "GCF_000146045.2", "score" => 0.82)
    end
  end

  it "starts comparison for a browser job whose reference is already selected" do
    job = Job.create!(job_type: :file, status: :running,
                      precheck_state: Job::PRECHECK_AUTO_SELECTED,
                      genome_file_path: "/data/uploads/job_w/up.fna")
    allow(ReferenceComparisonJob).to receive(:perform_async)

    described_class.new(job, { "success" => true, "accession" => "GCF_X.1",
                               "similarity_score" => 0.9, "genome" => nil }).finalize!

    expect(job.reload.status).to eq("running")
    expect(job.comparison_status).to eq("pending")
  end

  it "starts Helixer beside the comparison, and a Helixer problem never stops the comparison" do
    job = Job.create!(job_type: :file, status: :running, genome_file_path: "/data/uploads/job_x/up.fna")
    result = { "success" => true, "accession" => "GCF_000146045.2", "similarity_score" => 0.71, "genome" => nil }
    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id)
    expect(HelixerPrediction).to receive(:start!).with(job).and_call_original

    described_class.new(job, result).finalize!

    # No GCF_000146045.2 genome here, so no lineage: recorded, not raised.
    expect(job.reload.helixer_prediction).to have_attributes(state: "unavailable")
    expect(job.comparison_status).to eq("pending")
  end
end
