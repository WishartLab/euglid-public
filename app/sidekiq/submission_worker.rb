# The workers a submission runs through. Their first argument is a Job's job_id,
# which is how SubmissionFailure finds the row once Sidekiq gives up on them.
#
# A failure nobody anticipated is retried by Sidekiq, so it does not fail the job
# here: the job stays running on the step it was on, and the person watching its
# page never sees a failure that the retry might still undo. Its raw text goes to
# the log and to jobs.error_detail, which only admins see. When no attempt is
# left, SubmissionFailure — a Sidekiq death handler — marks the job failed with a
# sentence naming that step.
#
# Failures a worker anticipates (a wrong genome build, a refused file) are not
# this: the worker fails the job itself, in words written for the submitter, and
# does not re-raise.
module SubmissionWorker
  # Keep the raw text for us, leave the job running, and re-raise so Sidekiq
  # retries — or, out of attempts, hands it to SubmissionFailure.
  def record_unexpected!(job, error)
    detail = "#{error.class}: #{error.message}".truncate(1000)
    logger.error("#{self.class.name} #{job&.job_id}: #{detail}")
    job&.update!(error_detail: detail)
    raise error
  end
end
