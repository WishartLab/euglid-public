# Checks on a Helixer prediction queued by the Helixer service every INTERVAL, then
# adds its predictions to the comparison's results (POST /process/helixer-merge
# on the pipeline host) or ends it with the reason.
#
# The comparison and Helixer run side by side and either may finish first.
# Predictions are added only once the job has completed with its transferred
# genes; until then a finished prediction waits here. The job's results never
# wait for Helixer, and nothing here changes them: a prediction that fails
# leaves the transferred results as they are.
#
# Each check is one short request, so a deploy or a restart only delays the
# next one. Adding predictions twice writes the same files, so a repeated check
# or a late answer changes nothing: a prediction ends once (HelixerPrediction#finish!).
class HelixerPollJob
  include Sidekiq::Job
  sidekiq_options queue: :helixer, retry: 3

  INTERVAL = 60.seconds
  MERGING = "Adding the predictions to the results".freeze
  # A repeated check waits this long for a merge another check started; past it
  # (that check was killed by a restart), it merges again. Merging twice writes
  # the same files, one merge at a time per job on the pipeline host.
  MERGE_GUARD = 30.minutes

  # Ends a running prediction, and reclaims the upload when the comparison has
  # stopped reading it too. Nothing happens when it had already ended.
  def self.finish(job, state, **attributes)
    prediction = job&.helixer_prediction
    released = prediction&.finish!(state, **attributes)
    return if released.nil?

    Rails.logger.info("Helixer #{job.job_id}: #{state}#{attributes[:reason] ? " (#{attributes[:reason]})" : ''}")
    JobArtifacts.reclaim_upload!(job) if released && job.completed?
  end

  def self.record_waiting(prediction, state)
    return unless state["state"] == "queued"

    ahead = state["ahead"].to_i
    step = ahead.zero? ? "Waiting for the GPU" : "Waiting for #{ahead} other #{'prediction'.pluralize(ahead)} on the GPU"
    prediction.update!(step: step, queue_ahead: ahead) unless prediction.step == step && prediction.queue_ahead == ahead
  end

  def perform(job_id, attempt)
    job = Job.find_by(job_id: job_id)
    prediction = job&.helixer_prediction
    return unless prediction&.active?
    return if job.cancelled? # HelixerCancelJob ends it

    state = BioServiceClient.helixer_state(job_id)
    prediction.reachable!
    if state["state"] != "unknown" && state["attempt"].to_i != attempt
      return logger.warn("Helixer #{job_id}: the Helixer service holds attempt #{state['attempt']}, not #{attempt}; " \
                         "this check stops")
    end

    if job.failed? && %w[queued running].include?(state["state"])
      # Nothing to add the predictions to: free the GPU for the next one.
      BioServiceClient.cancel_helixer(job_id)
      return self.class.finish(job, "failed",
                               reason: "The comparison did not complete, so there are no results to add predictions to")
    end

    case state["state"]
    when "queued"
      self.class.record_waiting(prediction, state)
      check_again(job_id, attempt)
    when "running"
      running(job, prediction, attempt, state)
    when "completed"
      add_predictions(job, prediction, attempt)
    when "failed"
      failed!(job, prediction, attempt, state["error"] || {})
    when "cancelled"
      self.class.finish(job, "failed", reason: "Helixer was cancelled by the Helixer service")
    else
      # The host no longer knows it (its queue was cleared): queue it again.
      logger.warn("Helixer #{job_id}: unknown to the Helixer service; queueing attempt #{attempt} again")
      HelixerPredictionJob.perform_async(job_id, attempt)
    end
  rescue BioServiceClient::NotConfigured
    self.class.finish(job, "unavailable", reason: "Helixer is not set up on this server yet",
                                          error_detail: "HELIXER_SERVICE_URL is not set")
  rescue BioServiceClient::Unavailable => e
    if prediction.unreachable!
      self.class.finish(job, "failed", reason: "The Helixer service could not be reached",
                                       error_detail: "Unreachable since #{prediction.unreachable_since.iso8601}: " \
                                                     "#{e.message}".truncate(1000))
    else
      logger.warn("Helixer #{job_id}: host unreachable (#{e.message}); checking again later")
      check_again(job_id, attempt)
    end
  end

  private

  def check_again(job_id, attempt)
    self.class.perform_in(INTERVAL, job_id, attempt)
  end

  def running(job, prediction, attempt, state)
    logger.warn("Helixer #{job.job_id}: its worker is not running") if state["worker_alive"] == false
    # The service says where the run is ("Waiting for a GPU on Hugging Face
    # (a10g-large)", "Predicting genes on Hugging Face (A10G 24 GB)").
    step = state["step"].presence || "Predicting genes on the GPU"
    if prediction.running_since.nil?
      prediction.update!(running_since: Time.current, step: step, queue_ahead: nil)
    elsif prediction.step != step
      prediction.update!(step: step)
    end
    if prediction.running_since < HelixerPrediction.max_run.ago
      BioServiceClient.cancel_helixer(job.job_id)
      hours = (HelixerPrediction.max_run / 1.hour).round
      return self.class.finish(job, "failed", reason: "Helixer ran for more than #{hours} hours and was stopped")
    end
    check_again(job.job_id, attempt)
  end

  # Helixer has finished; its predictions go into the results
  # once the comparison has published them.
  def add_predictions(job, prediction, attempt)
    if job.failed?
      return self.class.finish(job, "failed",
                               reason: "The comparison did not complete, so there are no results to add predictions to")
    end
    unless job.completed? && job.comparison_status == "completed"
      step = "Waiting for the comparison's results"
      prediction.update!(step: step, queue_ahead: nil) unless prediction.step == step
      return check_again(job.job_id, attempt)
    end

    claimed = prediction.with_lock do
      next false if prediction.step == MERGING && prediction.updated_at > MERGE_GUARD.ago

      prediction.update!(step: MERGING)
      true
    end
    return check_again(job.job_id, attempt) unless claimed

    begin
      result = BioServiceClient.merge_helixer(job_id: job.job_id, upload_dir: File.dirname(job.genome_file_path),
                                              upload_fasta_path: job.genome_file_path)
    rescue BioServiceClient::Unavailable
      prediction.update!(step: "Waiting to add the predictions") # free the guard for the next check
      raise
    rescue BioServiceClient::Error => e
      # The pipeline host refused the request: asking again would be refused again.
      return self.class.finish(job, "failed", reason: "Helixer's predictions could not be added to the results",
                                              error_detail: "#{e.class}: #{e.message}".truncate(1000))
    end
    if result["success"] && artifacts_present?(job)
      self.class.finish(job, "completed", summary: result["summary"] || {}, run: result["run"] || {})
    elsif result["success"]
      self.class.finish(job, "failed", reason: "Helixer's predictions could not be saved",
                                       error_detail: "The merge reported success, but its files are missing")
    else
      self.class.finish(job, "failed", reason: merge_reason(result), run: result["run"] || {},
                                       error_detail: result["error"].to_s.truncate(1000))
    end
  end

  def artifacts_present?(job)
    dir = File.dirname(job.genome_file_path)
    HelixerPrediction::ARTIFACTS.all? { |name| File.file?(File.join(dir, name)) }
  end

  def merge_reason(result)
    case result["error_kind"]
    when "malformed_output" then "Helixer's output could not be read as gene models"
    when "missing" then "A file Helixer's predictions need was missing: #{result['error'].to_s.truncate(200)}"
    else "Helixer's predictions could not be added to the results"
    end
  end

  # The first attempt that fails runs again; the last ends it.
  def failed!(job, prediction, attempt, error)
    detail = "HTTP #{error['status']}: #{error['type']}: #{error['detail']}".truncate(1000)
    if attempt < HelixerPredictionJob::MAX_ATTEMPTS
      logger.warn("Helixer #{job.job_id}: attempt #{attempt} failed (#{detail.truncate(300)}); " \
                  "running attempt #{attempt + 1}")
      prediction.update!(error_detail: detail, step: "Running Helixer again", running_since: nil)
      HelixerPredictionJob.perform_async(job.job_id, attempt + 1)
    else
      self.class.finish(job, "failed", reason: failure_reason(error), error_detail: detail)
    end
  end

  def failure_reason(error)
    detail = error["detail"].to_s
    return "No GPU was available on the Helixer host" if detail.include?("No GPU is visible")
    return "Helixer ran out of memory" if detail.match?(/out of memory|OOM/i)
    return "Helixer was interrupted repeatedly" if error["type"] == "Interrupted"
    return "The uploaded FASTA could not be read for Helixer" if detail.include?("uploaded FASTA is missing")

    "Helixer did not finish"
  end
end
