# Stops the comparison of a cancelled FASTA submission on the pipeline host,
# then removes the submission's files.
#
# Api::JobsController#cancel queues this when the job's comparison is on the
# host. One still queued there never runs; one running is stopped within a few
# seconds, tools and all, and frees the host's worker for the next comparison.
# The upload directory goes only once the host says the comparison has
# stopped, since until then it is still reading the upload and writing beside
# it, and would recreate the directory.
class ReferenceComparisonCancelJob
  include Sidekiq::Job
  sidekiq_options queue: :fasta_comparison, retry: 3

  INTERVAL = 10.seconds
  # A pipeline host that cannot be reached is asked again, for as long as it
  # takes: its comparison would otherwise run to the end.
  UNREACHABLE_RETRY = 60.seconds

  def perform(job_id)
    job = Job.find_by(job_id: job_id)
    return unless job&.cancelled?

    state = BioServiceClient.cancel_comparison(job_id)
    if %w[queued running].include?(state["state"])
      return self.class.perform_in(INTERVAL, job_id)
    end

    # Helixer may still be reading the upload; then
    # HelixerCancelJob removes the files once it has stopped too.
    unless HelixerPrediction.comparison_released!(job)
      return logger.info("Reference comparison #{job_id}: #{state['state']} on the pipeline host; " \
                         "Helixer removes the files once it has stopped")
    end

    logger.info("Reference comparison #{job_id}: #{state['state']} on the pipeline host; removing its files")
    JobArtifacts.remove!(job)
  rescue BioServiceClient::Unavailable => e
    logger.warn("Reference comparison #{job_id}: pipeline host unreachable (#{e.message}); " \
                "cancelling again in #{UNREACHABLE_RETRY.inspect}")
    self.class.perform_in(UNREACHABLE_RETRY, job_id)
  end
end
