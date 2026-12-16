require "rails_helper"

RSpec.describe SelectParkedReferencesJob do
  let!(:reference) { Genome.create!(accession_number: "GCF_A.1", status: "complete") }
  let(:candidates) do
    [ { "rank" => 1, "accession" => "GCF_A.1", "score" => 0.91, "above_threshold" => true, "estimated_ani" => 0.99 } ]
  end

  def parked(**attrs)
    Job.create!(job_type: :file, status: :running, precheck_state: Job::PRECHECK_AWAITING,
                awaiting_confirmation_at: 3.hours.ago, match_candidates: candidates,
                genome_file_path: "/data/uploads/job_p/genome.fasta", **attrs)
  end

  before { allow(ReferenceComparisonJob).to receive(:perform_async) }

  it "selects the top candidate of every job parked on the retired gate" do
    job = parked
    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id)

    described_class.new.perform

    job.reload
    expect(job.precheck_state).to eq(Job::PRECHECK_AUTO_SELECTED)
    expect(job.result_accession).to eq("GCF_A.1")
    expect(job.comparison_status).to eq("pending")
  end

  it "leaves jobs that are not parked alone" do
    scanning = Job.create!(job_type: :file, status: :running, precheck_state: Job::PRECHECK_SCANNING,
                           genome_file_path: "/data/uploads/job_s/genome.fasta")
    expect(ReferenceComparisonJob).not_to receive(:perform_async)

    described_class.new.perform

    expect(scanning.reload.precheck_state).to eq(Job::PRECHECK_SCANNING)
  end

  it "carries on past a job it cannot select" do
    broken = parked
    fine = parked
    allow(ReferenceSelection).to receive(:new).and_call_original
    allow(ReferenceSelection).to receive(:new).with(having_attributes(id: broken.id), anything)
                                              .and_raise(ActiveRecord::StatementInvalid, "boom")

    described_class.new.perform

    expect(fine.reload.result_accession).to eq("GCF_A.1")
    expect(broken.reload.precheck_state).to eq(Job::PRECHECK_AWAITING)
  end

  it "is scheduled, and the expiry it replaced is not" do
    source = Rails.root.join("config/initializers/sidekiq.rb").read
    expect(source).to include('"class" => "SelectParkedReferencesJob"')
    expect(source).not_to include("ExpirePrecheckJobsJob")
  end
end
