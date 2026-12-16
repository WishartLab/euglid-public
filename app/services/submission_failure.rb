# Fails a submission once its worker has no attempt left.
#
# Sidekiq calls this as a death handler: after the last retry of a job fails, or
# when a job is discarded instead of retried. Until then a SubmissionWorker
# leaves the job running on its step, so a person is only ever told about a
# failure that is final. They read which step failed and whether it was
# retried; the raw diagnostic stays in jobs.error_detail.
#
# One handler for every submission worker, rather than a retries_exhausted block
# in each, because Sidekiq skips that block for a discarded job and runs this.
# Registered in config/initializers/sidekiq.rb.
class SubmissionFailure
  # job_hash is Sidekiq's record of the job: its class, its arguments, and
  # retry_count, which counts the retries that ran (0 when none did).
  def self.finalize!(job_hash, error = nil)
    worker = job_hash["class"].to_s.safe_constantize
    return unless worker.is_a?(Class) && worker.include?(SubmissionWorker)

    fail!(Job.find_by(job_id: Array(job_hash["args"]).first), retries: job_hash["retry_count"].to_i, error: error)
  end

  # Fails a job that is still active, saying which step failed and how often it
  # was retried. Also called directly when a comparison's last attempt failed on
  # the pipeline host (ReferenceComparisonPollJob).
  def self.fail!(job, retries:, error: nil)
    # A finished job was already told what happened, by the worker itself.
    return unless job&.active?

    # A message a worker left for the person is theirs to read; otherwise all
    # that can honestly be said is where it failed.
    message = job.error_message.presence || sentence(job.current_step, retries)
    updates = { status: :failed, error_message: message, completed_at: Time.current }
    updates[:error_detail] = "#{error.class}: #{error.message}".truncate(1000) if error && job.error_detail.blank?
    # The results page reads the comparison's own state, and would otherwise
    # keep saying the comparison is still processing.
    if job.comparison_status.in?(%w[pending running])
      updates.merge!(comparison_status: "failed", comparison_error: message)
    end
    job.update!(updates)
  end

  def self.sentence(step, retries)
    text = if step.present?
      "We encountered an error in the “#{step}” step of the pipeline."
    else
      "We encountered an error in the pipeline."
    end
    return text if retries.zero?

    "#{text} It was retried #{retries == 1 ? 'once' : "#{retries} times"} and failed again."
  end
end
