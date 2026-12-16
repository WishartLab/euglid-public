require "rails_helper"

# The one place a submission is failed once Sidekiq gives up on it. Until then its
# worker leaves it running on its step, so a person only ever reads a failure
# that is final: which step, and whether it was retried. The job hashes below are
# Sidekiq's own record of a dead job — retry_count counts the retries that ran.
RSpec.describe SubmissionFailure do
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :running, current_step: "Ingesting variants",
                error_detail: "NoMethodError: undefined method 'x' for nil")
  end

  def dead(worker: "VariantIngestJob", retry_count: 1, args: [ job.job_id ])
    { "class" => worker, "args" => args, "retry_count" => retry_count }
  end

  it "fails the job with a sentence naming the step, and says it was retried" do
    described_class.finalize!(dead, NoMethodError.new("undefined method 'x' for nil"))
    job.reload

    expect(job.status).to eq("failed")
    expect(job.completed_at).to be_present
    expect(job.error_message).to eq(
      "We encountered an error in the “Ingesting variants” step of the pipeline. " \
      "It was retried once and failed again."
    )
  end

  # A discarded job dies on its first attempt: Sidekiq records retry_count 0,
  # and no retry ran.
  it "says nothing about a retry when none ran" do
    described_class.finalize!(dead(retry_count: 0))
    expect(job.reload.error_message).to eq("We encountered an error in the “Ingesting variants” step of the pipeline.")
  end

  # A comparison whose last attempt failed on the pipeline host is failed by its
  # poll, not by Sidekiq.
  it "fails a job directly, counting the attempts that ran before" do
    described_class.fail!(job.reload, retries: 1, error: RuntimeError.new("minimap2 failed"))
    expect(job.reload.status).to eq("failed")
    expect(job.error_message).to end_with("It was retried once and failed again.")
  end

  it "keeps the raw diagnostic out of the message, where only admins see it" do
    described_class.finalize!(dead)
    job.reload

    expect(job.error_message).not_to include("NoMethodError")
    expect(job.error_detail).to eq("NoMethodError: undefined method 'x' for nil")
  end

  it "records the diagnostic when the worker could not" do
    job.update!(error_detail: nil)
    described_class.finalize!(dead, RuntimeError.new("boom"))
    expect(job.reload.error_detail).to eq("RuntimeError: boom")
  end

  it "keeps a message the worker left for the person" do
    job.update!(error_message: "The VCF was called against GRCh37; EUGLID annotates GRCh38.")
    described_class.finalize!(dead)
    expect(job.reload.error_message).to eq("The VCF was called against GRCh37; EUGLID annotates GRCh38.")
  end

  # The results page reads the comparison's own state and would otherwise keep
  # saying it is still processing.
  it "fails a comparison that was still building" do
    job.update!(comparison_status: "running", current_step: "Aligning the upload to the reference")
    described_class.finalize!(dead(worker: "ReferenceComparisonJob"))
    job.reload

    expect(job.comparison_status).to eq("failed")
    expect(job.comparison_error).to eq(job.error_message)
  end

  it "says where it failed even when no step was recorded" do
    job.update!(current_step: nil)
    described_class.finalize!(dead)
    expect(job.reload.error_message).to start_with("We encountered an error in the pipeline.")
  end

  # The worker already told the person what happened, in its own words.
  it "leaves a job that already finished alone" do
    job.update!(status: :failed, error_message: "This file is GRCh37 — …")
    described_class.finalize!(dead)
    expect(job.reload.error_message).to eq("This file is GRCh37 — …")
  end

  it "ignores workers that are not about a submission" do
    described_class.finalize!(dead(worker: "RegulatoryEnrichmentJob", args: [ job.job_id ]))
    described_class.finalize!(dead(worker: "NoSuchWorker"))
    expect(job.reload.status).to eq("running")
  end

  it "does nothing when the job row is gone" do
    expect { described_class.finalize!(dead(args: [ "job_000000000000" ])) }.not_to raise_error
  end
end
