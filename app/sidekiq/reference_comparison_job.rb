# Builds the minimap2 comparison of an uploaded FASTA (Track A) against its
# matched reference, then records the outcome on the Job. Enqueued by
# JobResultFinalizer when a `file` submission resolves to a reference.
#
# This job exports the reference's annotation beside the upload and queues the
# comparison on the pipeline host, whose comparison worker runs it apart from
# the host's web service (bioservice/services/comparison_queue.py) and writes
# the cgview-comparative-v1 JSON and the report into the job's upload dir.
# ReferenceComparisonPollJob then checks on it until it finishes. No request
# stays open while it runs, so neither side has a time limit, and a deploy
# (which restarts Sidekiq and the host's web service) does not restart it. The
# parent Job stays running until the comparison, metadata, and candidate-gene
# artifacts exist.
#
# A comparison that fails on the host runs once more, as attempt 2; when that
# fails too, ReferenceComparisonPollJob fails the job.
class ReferenceComparisonJob
  include Sidekiq::Job
  include SubmissionWorker
  # Its own capsule (config/initializers/sidekiq.rb), shared with the polls.
  sidekiq_options queue: :fasta_comparison, retry: 1

  MAX_ATTEMPTS = 2
  # A pipeline host that cannot be reached is tried again this much later, for
  # as long as it takes; it never fails the comparison.
  UNREACHABLE_RETRY = 60.seconds

  def perform(job_id, attempt = 1)
    job = Job.find_by(job_id: job_id)
    return logger.error("Job #{job_id} not found") unless job
    # Cancelled before its comparison was queued.
    return logger.info("Job #{job_id} is #{job.status}; not comparing") unless job.active?

    if job.result_accession.blank? || job.genome_file_path.blank?
      return logger.warn("Job #{job_id} is not a reference match; skipping comparison")
    end

    if job.upload_purged?
      # The comparison already succeeded once and the FASTA was reclaimed, so
      # there is nothing left to align. Re-running would fail on a missing file.
      return logger.warn("Job #{job_id} upload was purged; comparison already built")
    end

    # A re-run (after a restart) whose attempt is already on the host only goes
    # back to checking on it: exporting the reference again would replace files
    # the comparison may be reading.
    if queued_already?(job_id, attempt)
      logger.info("Reference comparison #{job_id}: attempt #{attempt} is already on the pipeline host")
      return ReferenceComparisonPollJob.perform_in(ReferenceComparisonPollJob::INTERVAL, job_id, attempt)
    end

    SubmissionRunReceipt.event(job, "comparison_started")
    job.update!(
      status: :running,
      comparison_status: "running",
      progress: [ job.progress.to_i, 62 ].max,
      current_step: "Preparing reference genome for comparison",
      completed_at: nil
    )

    # Stays beside the upload until the comparison finishes, for the pipeline
    # host to read; ReferenceComparisonPollJob removes it.
    reference_inputs = SubmissionRunReceipt.measure(job, "reference_annotation_export") do
      SubmissionReference.prepare!(job.result_accession, File.dirname(job.genome_file_path))
    end
    logger.info("Reference comparison #{job_id}: exported #{reference_inputs[:stats].to_json}")
    # Every path here goes out through portable_path: the upload directory and the
    # reference FASTA are built from Rails.root, and the pipeline host can only
    # open their real locations under the shared data directory.
    payload = {
      **reference_inputs.except(:stats, :provenance).transform_values { |path| BioServiceClient.portable_path(path) },
      reference_provenance: reference_inputs[:provenance],
      target_accession: job.result_accession,
      # query_accession is required by the endpoint but ignored for the local
      # query path; it doubles as the upload ring label.
      query_accession:  "user_#{job.job_id}",
      query_fasta_path: BioServiceClient.portable_path(job.genome_file_path),
      query_label:      "user_#{job.job_id}",
      job_id:           job.job_id,
      # Keep every durable comparison artifact with the submission that owns
      # it. The bioservice also stages its temporary reference/PAF files under
      # this directory and removes that workspace before returning.
      out_dir:          BioServiceClient.portable_path(File.dirname(job.genome_file_path)),
      pipeline_parameters: { preset: preset_for(job) },
      attempt:          attempt
    }
    # Cancelled while the reference was exported: ReferenceComparisonCancelJob
    # removes the files, and there is nothing to queue.
    return logger.info("Job #{job_id} was cancelled; not queueing its comparison") if job.reload.cancelled?

    state = BioServiceClient.queue_comparison(payload)
    logger.info("Reference comparison #{job_id}: attempt #{attempt} #{state['state']} on the pipeline host")
    ReferenceComparisonPollJob.record_waiting(job, state)
    ReferenceComparisonPollJob.perform_in(ReferenceComparisonPollJob::INTERVAL, job_id, attempt)
  rescue BioServiceClient::Unavailable => e
    logger.warn("Reference comparison #{job_id}: pipeline host unreachable (#{e.message}); " \
                "trying again in #{UNREACHABLE_RETRY.inspect}")
    self.class.perform_in(UNREACHABLE_RETRY, job_id, attempt)
  rescue => e
    # The job stays running on its step while Sidekiq retries, and
    # SubmissionFailure fails it, comparison included, once no attempt is left.
    # The chosen reference stays recorded for the retry.
    record_unexpected!(job, e)
  end

  private

  def queued_already?(job_id, attempt)
    state = BioServiceClient.comparison_state(job_id)
    state["state"].in?(%w[queued running completed]) && state["attempt"].to_i >= attempt
  end

  # minimap2's asm presets are tuned for a divergence band (asm5 "far below
  # 5%", asm10 "below 10%", asm20 "below 20%"). sourmash's ANI estimate for the
  # chosen candidate places the pair in one of those bands. A candidate that
  # carries an explicit nil estimate was too distant for sourmash to estimate
  # at all, which is the most permissive band; candidates recorded before the
  # estimate existed fall back to the weak-match label.
  ANI_PRESET_BANDS = [ [ 0.99, "asm5" ], [ 0.95, "asm10" ] ].freeze

  def preset_for(job)
    candidate = chosen_candidate(job)
    return (candidate && candidate["above_threshold"] == false ? "asm20" : "asm10") unless candidate&.key?("estimated_ani")

    ani = candidate["estimated_ani"]
    return "asm20" unless ani.is_a?(Numeric)

    band = ANI_PRESET_BANDS.find { |floor, _preset| ani >= floor }
    band ? band.last : "asm20"
  end

  def chosen_candidate(job)
    Array(job.match_candidates).find do |item|
      item["accession"] == job.result_accession
    end
  end
end
