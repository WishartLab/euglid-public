# Sidekiq::WorkSet. A Sidekiq process does not load it by itself, and the test
# suite does, so leaving this out fails only in production.
require "sidekiq/api"

# The second step of a deletion the submitter asked for: see SubmissionDeletion.
class SubmissionDeletionJob
  include Sidekiq::Job
  sidekiq_options queue: :low, retry: 10

  BUSY_RETRY = 1.minute
  HOST_RETRY = 10.seconds
  UNREACHABLE_RETRY = 1.minute

  def perform(job_id)
    job = Job.find_by(job_id: job_id)
    return unless job && SubmissionDeletion.requested?(job)
    # A worker that was cancelled stops at its next check. Deleting the row under
    # it would hide the cancellation it is looking for.
    return self.class.perform_in(BUSY_RETRY, job_id) if worker_running?(job_id)
    return self.class.perform_in(HOST_RETRY, job_id) if comparison_running?(job) || helixer_running?(job)

    SubmissionDeletion.finish!(job)
    logger.info("Submission #{job_id}: deleted at the submitter's request")
  rescue BioServiceClient::Unavailable => e
    logger.warn("Submission #{job_id}: pipeline host or Helixer service unreachable (#{e.message}); deleting again in #{UNREACHABLE_RETRY.inspect}")
    self.class.perform_in(UNREACHABLE_RETRY, job_id)
  end

  private

  def worker_running?(job_id)
    Sidekiq::WorkSet.new.any? do |_process, _thread, work|
      work.job.jid != jid && Array(work.job.args).first == job_id
    end
  end

  def comparison_running?(job)
    return false unless job.file? && job.comparison_status == "running"

    %w[queued running].include?(BioServiceClient.cancel_comparison(job.job_id)["state"])
  end

  # A FASTA job completes while Helixer may still be predicting, as a Hugging
  # Face Job with a copy of the genome. The Helixer service stops that Job and
  # deletes the copy once it is told to cancel. The row waits for that, because
  # nothing else here would know of the run. It asks for as long as the service
  # cannot be reached, rather than leave the genome there until the run ends.
  def helixer_running?(job)
    return false unless job.helixer_prediction&.active? && BioServiceClient.helixer_url

    %w[queued running].include?(BioServiceClient.cancel_helixer(job.job_id)["state"])
  end
end
