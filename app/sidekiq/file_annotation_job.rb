class FileAnnotationJob
  include Sidekiq::Job
  include SubmissionWorker
  sidekiq_options queue: :genome_processing, retry: 1

  def perform(job_id)
    job = Job.find_by(job_id: job_id)
    return logger.error("Job #{job_id} not found") unless job

    SubmissionRunReceipt.event(job, "matching_started")
    job.update!(status: :running, started_at: Time.current,
                current_step: "Starting file annotation")
    logger.info("File annotation job #{job_id}: #{job.genome_filename}")

    # Named by accession: the genome is downloaded first, and a retry after a
    # later failure finds it already in place.
    if job.genome_accession.present? && job.genome_file_path.blank?
      return unless GenomeAccessionFetch.new(job).fetch!
    end

    payload = {
      job_id:              job.job_id,
      genome_file_path:    BioServiceClient.portable_path(job.genome_file_path),
      reference_accession: job.reference_accession
    }.compact
    # After the compact: `false` is meaningful here and would be dropped by it.
    payload[:precheck] = true if job.precheck_gated?

    result = BioServiceClient.post("/process/file-annotation", payload,
                                   url: BioServiceClient.pipeline_url)

    # Cancelled while it was being matched. The bioservice does not stop for
    # that, and its answer, often an error once the upload is deleted, must not
    # turn the cancelled job into a failed or running one.
    if job.reload.cancelled?
      return logger.info("File annotation job #{job_id} was cancelled during matching; result discarded")
    end

    # Browser submission: the bioservice scanned and ranked, and hands the
    # ranking back (`awaiting_confirmation` is its name for that) rather than
    # choosing. Rails selects the top candidate and keeps the ranking on the
    # job. Caught before the finalizer, which would store none of it.
    if result["awaiting_confirmation"]
      selected = ReferenceSelection.new(job, result).select!
      logger.info("File annotation job #{job_id} selected #{selected.result_accession.inspect} " \
                  "from #{Array(result['candidates']).size} candidates")
      return
    end

    JobResultFinalizer.new(job, result).finalize!
    logger.info("File annotation job #{job_id} finalized: #{result['accession'] || result['error']}")
  rescue => e
    # An unreachable bioservice included: it is on our side, often a deploy
    # restarting it, and a retry a few seconds later usually finds it back.
    record_unexpected!(job, e)
  end
end
