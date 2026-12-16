# Queues a FASTA submission's Helixer prediction on the Helixer service
# (HelixerPrediction; bioservice services/helixer_queue.py), then leaves it to
# HelixerPollJob. HelixerPrediction.start! queues this as the reference is
# selected, beside the comparison, with the lineage model already chosen.
#
# The Helixer service runs at most HELIXER_GPU_SLOTS Hugging Face Jobs at once and
# holds the rest in its queue, which bounds what they cost. A service that cannot be reached is
# asked again every UNREACHABLE_RETRY until HELIXER_UNREACHABLE_HOURS have
# passed, and the prediction then fails; the comparison is never affected.
class HelixerPredictionJob
  include Sidekiq::Job
  sidekiq_options queue: :helixer, retry: 3

  MAX_ATTEMPTS = 2
  UNREACHABLE_RETRY = 5.minutes

  def perform(job_id, attempt = 1)
    job = Job.find_by(job_id: job_id)
    prediction = job&.helixer_prediction
    return unless prediction&.active?
    # HelixerCancelJob stops it on the host and ends it.
    return if job.cancelled?
    return HelixerPollJob.finish(job, "failed", reason: "The upload was removed before Helixer could read it") if
      job.upload_purged? || job.genome_file_path.blank?
    return HelixerPollJob.finish(job, "failed", reason: "The comparison did not complete") if job.failed?

    if on_host_already?(job_id, attempt)
      return HelixerPollJob.perform_in(HelixerPollJob::INTERVAL, job_id, attempt)
    end

    answer = BioServiceClient.queue_helixer(job_id: job_id, attempt: attempt, lineage: prediction.lineage,
                                            upload_fasta_path: job.genome_file_path,
                                            out_dir: File.dirname(job.genome_file_path))
    prediction.reachable!
    if answer["state"] == "unavailable"
      return HelixerPollJob.finish(job, "unavailable", reason: answer["reason"].to_s.truncate(500).presence ||
                                                                "Helixer cannot run this lineage's model here")
    end

    prediction.update!(attempt: attempt)
    HelixerPollJob.record_waiting(prediction, answer)
    HelixerPollJob.perform_in(HelixerPollJob::INTERVAL, job_id, attempt)
  rescue BioServiceClient::NotConfigured
    HelixerPollJob.finish(job, "unavailable", reason: "Helixer is not set up on this server yet",
                                              error_detail: "HELIXER_SERVICE_URL is not set")
  rescue BioServiceClient::Unavailable => e
    if prediction.unreachable!
      HelixerPollJob.finish(job, "failed", reason: "The Helixer service could not be reached",
                                           error_detail: "Unreachable since #{prediction.unreachable_since.iso8601}: " \
                                                         "#{e.message}".truncate(1000))
    else
      logger.warn("Helixer #{job_id}: Helixer service unreachable (#{e.message}); trying again in #{UNREACHABLE_RETRY.inspect}")
      self.class.perform_in(UNREACHABLE_RETRY, job_id, attempt)
    end
  rescue BioServiceClient::Error => e
    # The host refused the request (a path outside shared storage, a bad job
    # id): asking again would be refused again.
    HelixerPollJob.finish(job, "failed", reason: "The Helixer service refused the prediction",
                                         error_detail: "#{e.class}: #{e.message}".truncate(1000))
  end

  private

  def on_host_already?(job_id, attempt)
    state = BioServiceClient.helixer_state(job_id)
    state["state"].in?(%w[queued running completed]) && state["attempt"].to_i >= attempt
  end
end
