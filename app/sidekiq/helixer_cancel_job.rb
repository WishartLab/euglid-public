# Stops a cancelled FASTA submission's Helixer prediction (and its Hugging Face Job), then
# removes the submission's files once the comparison has stopped reading them
# too (HelixerPrediction.comparison_released!).
#
# Api::JobsController#cancel queues this beside ReferenceComparisonCancelJob.
# One still queued never runs; one running is stopped within a few seconds,
# with its Job. A service that cannot be reached is asked again every
# UNREACHABLE_RETRY; after HELIXER_UNREACHABLE_HOURS the prediction is ended
# and the files removed all the same.
class HelixerCancelJob
  include Sidekiq::Job
  sidekiq_options queue: :helixer, retry: 3

  INTERVAL = 10.seconds
  UNREACHABLE_RETRY = 60.seconds

  def perform(job_id)
    job = Job.find_by(job_id: job_id)
    return unless job&.cancelled?

    prediction = job.helixer_prediction
    return unless prediction

    if prediction.active? && BioServiceClient.helixer_url
      state = BioServiceClient.cancel_helixer(job_id)
      return self.class.perform_in(INTERVAL, job_id) if %w[queued running].include?(state["state"])
    end
    finish(job, prediction)
  rescue BioServiceClient::Unavailable => e
    if prediction.unreachable!
      logger.warn("Helixer #{job_id}: Helixer service unreachable since #{prediction.unreachable_since.iso8601}; " \
                  "ending the prediction and removing the files")
      finish(job, prediction)
    else
      logger.warn("Helixer #{job_id}: Helixer service unreachable (#{e.message}); cancelling again in #{UNREACHABLE_RETRY.inspect}")
      self.class.perform_in(UNREACHABLE_RETRY, job_id)
    end
  end

  private

  def finish(job, prediction)
    released = prediction.finish!("cancelled", reason: "The submission was cancelled")
    released = prediction.reload.comparison_released_at.present? if released.nil?
    if released
      logger.info("Helixer #{job.job_id}: stopped; removing the submission's files")
      JobArtifacts.remove!(job)
    end
  end
end
