require "rails_helper"

# The second step of "Delete now" (SubmissionDeletion): the rows.
RSpec.describe SubmissionDeletionJob do
  subject(:worker) { described_class.new.tap { |job| job.jid = "this-run" } }

  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, completed_at: 1.hour.ago,
                claim_digest: Digest::SHA256.hexdigest("x"))
  end
  let(:busy) { [] }

  before do
    allow(described_class).to receive(:perform_async)
    allow(described_class).to receive(:perform_in)
    allow(Sidekiq::WorkSet).to receive(:new).and_return(busy)
  end

  def run_for(job)
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::SINGLETON)
  end

  def running(jid:, args:)
    [ "process", "thread", double(job: double(jid: jid, args: args)) ]
  end

  it "removes the row and the analysis under it, and leaves other submissions'" do
    run = run_for(job)
    other = Job.create!(job_type: :vcf_file, status: :completed, completed_at: 1.hour.ago)
    kept = run_for(other)
    SubmissionDeletion.request!(job)

    worker.perform(job.job_id)

    expect(Job.exists?(job.id)).to be(false)
    expect(AnalysisRun.exists?(run.id)).to be(false)
    expect(AnalysisRun.exists?(kept.id)).to be(true)
  end

  it "touches only a submission whose deletion was asked for" do
    job.update!(status: :cancelled)

    worker.perform(job.job_id)
    worker.perform("job_000000000000")

    expect(Job.exists?(job.id)).to be(true)
  end

  it "waits for a cancelled worker to notice, not counting itself" do
    SubmissionDeletion.request!(job)
    busy << running(jid: "this-run", args: [ job.job_id ]) << running(jid: "ingest", args: [ job.job_id ])

    worker.perform(job.job_id)

    expect(Job.exists?(job.id)).to be(true)
    expect(described_class).to have_received(:perform_in).with(described_class::BUSY_RETRY, job.job_id)

    busy.pop
    worker.perform(job.job_id)
    expect(Job.exists?(job.id)).to be(false)
  end

  describe "a cancelled FASTA comparison still on the pipeline host" do
    let(:job) do
      Job.create!(job_type: :file, status: :cancelled, completed_at: 1.hour.ago, comparison_status: "running",
                  claim_digest: Digest::SHA256.hexdigest("x"))
    end

    it "keeps the files until the host has stopped reading them" do
      allow(JobArtifacts).to receive(:remove!).and_return(true)
      SubmissionDeletion.request!(job)
      expect(JobArtifacts).not_to have_received(:remove!)

      allow(BioServiceClient).to receive(:cancel_comparison).and_return({ "state" => "running" })
      worker.perform(job.job_id)
      expect(described_class).to have_received(:perform_in).with(described_class::HOST_RETRY, job.job_id)

      allow(BioServiceClient).to receive(:cancel_comparison).and_raise(BioServiceClient::Unavailable, "down")
      worker.perform(job.job_id)
      expect(described_class).to have_received(:perform_in).with(described_class::UNREACHABLE_RETRY, job.job_id)
      expect(Job.exists?(job.id)).to be(true)

      allow(BioServiceClient).to receive(:cancel_comparison).and_return({ "state" => "cancelled" })
      worker.perform(job.job_id)
      expect(JobArtifacts).to have_received(:remove!)
      expect(Job.exists?(job.id)).to be(false)
    end
  end

  # The results are published while Helixer may still be predicting, so this job is
  # completed, not running, and "Delete now" is offered.
  describe "a completed FASTA submission Helixer is still running on at Hugging Face" do
    let(:job) do
      Job.create!(job_type: :file, status: :completed, completed_at: 1.hour.ago, comparison_status: "completed",
                  claim_digest: Digest::SHA256.hexdigest("x"))
    end

    before do
      allow(BioServiceClient).to receive(:helixer_url).and_return("http://helixer.test")
      HelixerPrediction.create!(job: job, state: "running", lineage: "fungi", comparison_released_at: Time.current)
    end

    it "removes the files at once, and keeps the row until that run has been stopped" do
      allow(JobArtifacts).to receive(:remove!).and_return(true)
      SubmissionDeletion.request!(job)
      expect(JobArtifacts).to have_received(:remove!).once

      allow(BioServiceClient).to receive(:cancel_helixer).with(job.job_id).and_return({ "state" => "running" })
      worker.perform(job.job_id)
      expect(described_class).to have_received(:perform_in).with(described_class::HOST_RETRY, job.job_id)
      expect(Job.exists?(job.id)).to be(true)

      allow(BioServiceClient).to receive(:cancel_helixer).and_raise(BioServiceClient::Unavailable, "down")
      worker.perform(job.job_id)
      expect(described_class).to have_received(:perform_in).with(described_class::UNREACHABLE_RETRY, job.job_id)
      expect(Job.exists?(job.id)).to be(true)

      allow(BioServiceClient).to receive(:cancel_helixer).and_return({ "state" => "cancelled" })
      worker.perform(job.job_id)
      expect(JobArtifacts).to have_received(:remove!).twice
      expect(Job.exists?(job.id)).to be(false)
      expect(HelixerPrediction.count).to eq(0)
    end

    it "is picked up again by the nightly sweep, which never removes a row Helixer still runs on" do
      SubmissionDeletion.request!(job)
      expect(described_class).to have_received(:perform_async).once

      travel_to(8.days.from_now) { CleanupOldJobsJob.new.perform }

      expect(Job.exists?(job.id)).to be(true)
      expect(described_class).to have_received(:perform_async).with(job.job_id).twice
    end

    it "does not ask about a prediction that has ended, or when Helixer is not set up" do
      allow(BioServiceClient).to receive(:cancel_helixer)
      job.helixer_prediction.finish!("completed")
      SubmissionDeletion.request!(job)
      worker.perform(job.job_id)

      expect(BioServiceClient).not_to have_received(:cancel_helixer)
      expect(Job.exists?(job.id)).to be(false)

      unset = Job.create!(job_type: :file, status: :completed, completed_at: 1.hour.ago)
      HelixerPrediction.create!(job: unset, state: "running", lineage: "fungi")
      allow(BioServiceClient).to receive(:helixer_url).and_return(nil)
      SubmissionDeletion.request!(unset)
      worker.perform(unset.job_id)
      expect(Job.exists?(unset.id)).to be(false)
    end
  end

  # A fresh process with only what a worker has loaded: here the constant is
  # always present, so a missing require would pass every other example.
  it "loads what it needs to see the running workers" do
    script = 'require "active_support/all"; require "sidekiq"; load ARGV[0]; print defined?(Sidekiq::WorkSet).inspect'

    output, status = Open3.capture2(RbConfig.ruby, "-rbundler/setup", "-e", script,
                                    Rails.root.join("app/sidekiq/submission_deletion_job.rb").to_s)

    expect(status).to be_success
    expect(output).to eq('"constant"')
  end

  it "leaves a row the nightly sweep can still remove if this step never runs" do
    job.update!(status: :failed, completed_at: nil)
    SubmissionDeletion.request!(job)

    travel_to(8.days.from_now) { CleanupOldJobsJob.new.perform }

    expect(Job.exists?(job.id)).to be(false)
  end
end
