# Checks on a submission comparison that ReferenceComparisonJob queued on the
# pipeline host, every INTERVAL until it finishes; then completes the job, runs
# the next attempt, or fails the job.
#
# The host publishes the results before completeness (compleasm) has finished
# when it is the last thing running. The job completes then, and the checks go
# on (results_out) until the host is done, because completeness still reads the
# uploaded FASTA: only then are the upload and the reference export reclaimed.
#
# Each check is one short request, so a deploy or a Sidekiq restart only delays
# the next one, and a pipeline host that cannot be reached is checked again
# later, however long that takes. While the comparison runs, the host reports
# its steps to the job itself (/api/internal/jobs/:id/progress).
class ReferenceComparisonPollJob
  include Sidekiq::Job
  include SubmissionWorker
  sidekiq_options queue: :fasta_comparison, retry: 3

  INTERVAL = 30.seconds

  # Shows a comparison that waits on the host as waiting, rather than on the
  # step before it, and records its place in the queue (SubmissionQueue).
  def self.record_waiting(job, state)
    return unless state["state"] == "queued"

    ahead = state["ahead"].to_i
    step = ahead.zero? ? "Waiting for the comparison to start" :
                         "Waiting for #{ahead} other #{'comparison'.pluralize(ahead)} to finish"
    job.update!(current_step: step, comparison_queue_ahead: ahead) unless
      job.current_step == step && job.comparison_queue_ahead == ahead
  end

  def perform(job_id, attempt, results_out = false)
    job = Job.find_by(job_id: job_id)
    return unless job
    return unless results_out ? job.completed? : job.active? && job.comparison_status == "running"

    state = BioServiceClient.comparison_state(job_id)
    if state["state"] != "unknown" && state["attempt"].to_i != attempt
      return logger.warn("Reference comparison #{job_id}: the host holds attempt #{state['attempt']}, " \
                         "not #{attempt}; this check stops")
    end
    return after_results(job, attempt, state) if results_out

    if state["results"] && %w[queued running].include?(state["state"])
      # The results are out while completeness still runs.
      check_again(job_id, attempt, results_out: true) if complete!(job, attempt, state["results"])
      return
    end

    case state["state"]
    when "queued"
      self.class.record_waiting(job, state)
      check_again(job_id, attempt)
    when "running"
      logger.warn("Reference comparison #{job_id}: its worker is not running") if state["worker_alive"] == false
      # The host's first progress report clears it as well; this covers a
      # report that never arrived.
      job.update!(comparison_queue_ahead: nil) if job.comparison_queue_ahead
      check_again(job_id, attempt)
    when "completed"
      reclaim_inputs(job) if complete!(job, attempt, state["result"] || {})
    when "failed"
      failed!(job, attempt, host_error(state["error"] || {}))
    when "cancelled"
      # Only a cancelled job's comparison is cancelled, and its checks stop
      # above; never queue it again.
      logger.warn("Reference comparison #{job_id}: cancelled on the pipeline host; this check stops")
    else
      # The host no longer knows it (its queue was cleared): queue it again.
      logger.warn("Reference comparison #{job_id}: unknown to the pipeline host; queueing attempt #{attempt} again")
      ReferenceComparisonJob.perform_async(job_id, attempt)
    end
  rescue BioServiceClient::Unavailable => e
    logger.warn("Reference comparison #{job_id}: pipeline host unreachable (#{e.message}); checking again later")
    check_again(job_id, attempt, results_out: results_out)
  rescue => e
    record_unexpected!(job, e)
  end

  private

  def check_again(job_id, attempt, results_out: false)
    self.class.perform_in(INTERVAL, job_id, attempt, *([ true ] if results_out))
  end

  # The job is complete; waits for the host to finish what still ran after the
  # results (completeness), then reclaims the inputs. However the host's run
  # ends, the results stand.
  def after_results(job, attempt, state)
    return check_again(job.job_id, attempt, results_out: true) if %w[queued running].include?(state["state"])

    unless state["state"] == "completed"
      logger.warn("Reference comparison #{job.job_id}: ended #{state['state']} after its results " \
                  "(#{state.dig('error', 'detail').to_s.truncate(300)}); the results stand")
    end
    reclaim_inputs(job)
  end

  # Whether the job completed; a comparison without its artifacts is a failed
  # attempt instead.
  def complete!(job, attempt, result)
    unless comparison_artifacts_present?(job)
      failed!(job, attempt, RuntimeError.new("The comparison finished before its artifacts were written"))
      return false
    end

    job.update!(
      status: :completed,
      comparison_status: "completed",
      comparison_error: nil,
      error_message: nil,
      progress: 100,
      current_step: "Comparison complete",
      completed_at: Time.current
    )
    logger.info("Reference comparison #{job.job_id} done: #{result['cache_key']} " \
                "(#{result['alignment_count']} alignments)")
    true
  end

  def reclaim_inputs(job)
    cleanup_reference_input(job)

    # The comparison is done with the uploaded FASTA: the scan, the sourmash
    # sketch, minimap2, miniprot and compleasm have read it. comparison.json is
    # self-contained, so the results page keeps working. Only on success — a
    # failed comparison must keep the input so it can be retried. Helixer reads
    # it too, to send it to Hugging Face and when its predictions are added; while it
    # runs the FASTA stays, and HelixerPollJob reclaims it once it ends.
    unless HelixerPrediction.comparison_released!(job)
      return logger.info("Reference comparison #{job.job_id}: keeping the uploaded FASTA for Helixer")
    end

    JobArtifacts.reclaim_upload!(job)
  rescue => e
    # A cleanup problem must not turn a valid comparison back into a failed job.
    logger.warn("Reference comparison #{job.job_id}: upload cleanup failed: #{e.message}")
  end

  # The first attempt that fails runs again; the last fails the job, with the
  # host's own words kept for admins in error_detail. A refusal (HTTP 422,
  # bioservice/pipelines/refusals.py) is about the upload itself, such as a
  # genome with no alignment to its reference: running it again cannot change
  # the answer, so it fails the job at once, telling the submitter what the
  # host said.
  def failed!(job, attempt, error)
    detail = "#{error.class}: #{error.message}".truncate(1000)
    cleanup_reference_input(job)
    if refusal?(error)
      logger.warn("Reference comparison #{job.job_id}: refused on attempt #{attempt} (#{error.detail.truncate(300)})")
      job.update!(error_detail: detail, error_message: error.detail.truncate(1000))
      SubmissionFailure.fail!(job, retries: attempt - 1, error: error)
    elsif attempt < ReferenceComparisonJob::MAX_ATTEMPTS
      logger.warn("Reference comparison #{job.job_id}: attempt #{attempt} failed (#{error.message.truncate(300)}); " \
                  "running attempt #{attempt + 1}")
      job.update!(error_detail: detail)
      ReferenceComparisonJob.perform_async(job.job_id, attempt + 1)
    else
      job.update!(error_detail: detail)
      SubmissionFailure.fail!(job, retries: attempt - 1, error: error)
    end
  end

  def refusal?(error)
    error.is_a?(BioServiceClient::Error) && error.status.to_i == 422 && error.detail.is_a?(String) &&
      error.detail.present?
  end

  def host_error(error)
    BioServiceClient::Error.new("HTTP #{error['status']}: #{error['detail']}", status: error["status"],
                                                                                detail: error["detail"])
  end

  def cleanup_reference_input(job)
    dir = File.dirname(job.genome_file_path.to_s)
    %w[reference_genes.jsonl reference_proteins.faa].each do |name|
      path = File.join(dir, name)
      File.delete(path) if File.file?(path)
    end
  rescue => e
    logger.warn("Reference export cleanup failed: #{e.message}")
  end

  # The files a completed result of each assembly-report format holds, matching
  # REPORT_FILES_BY_FORMAT in bioservice/services/assembly_report.py.
  REPORT_ARTIFACTS = {
    "assembly-report-v1" => %w[assembly.report.json run.receipt.json alignment.paf transferred_genes.gff3
                               candidate_genes.tsv ambiguous_genes.tsv unsupported_genes.tsv],
    "assembly-report-v2" => %w[assembly.report.json run.receipt.json alignment.paf transferred_genes.gff3
                               candidate_genes.tsv ambiguous_genes.tsv unsupported_genes.tsv
                               unaligned_regions.tsv],
    "assembly-report-v3" => %w[assembly.report.json run.receipt.json alignment.paf transferred_genes.gff3
                               candidate_genes.tsv ambiguous_genes.tsv unsupported_genes.tsv
                               unaligned_regions.tsv assembly_differences.bedpe],
    "assembly-report-v4" => %w[assembly.report.json run.receipt.json alignment.paf transferred_genes.gff3
                               candidate_genes.tsv ambiguous_genes.tsv unsupported_genes.tsv
                               unaligned_regions.tsv assembly_differences.bedpe submission.cgview.json]
  }.freeze

  def comparison_artifacts_present?(job)
    dir = File.dirname(job.genome_file_path)
    required = %w[comparison.json comparison.metadata.json genes.json]
    metadata_path = File.join(dir, "comparison.metadata.json")
    report_format = File.file?(metadata_path) && JSON.parse(File.read(metadata_path))["report_format"]
    if report_format
      required += REPORT_ARTIFACTS.fetch(report_format) { REPORT_ARTIFACTS.fetch("assembly-report-v4") }
      receipt_path = File.join(dir, "run.receipt.json")
      return false unless File.file?(receipt_path)

      receipt = JSON.parse(File.read(receipt_path))
      return false unless receipt["outcome"] == "completed"

      completed = ->(name) { receipt.dig("stages")&.any? { |stage| stage["name"] == name && stage["outcome"] == "completed" } }
      if completed.call("miniprot_alignment")
        # A completed miniprot run may validly emit zero bytes (no protein hits).
        return false unless File.file?(File.join(dir, "protein_alignment.gff3"))
      end
      # Completeness and the contamination screen are optional; once one
      # completed, its table is part of the result.
      required += %w[busco_full_table.tsv] if completed.call("completeness_assessment")
      required += %w[contamination.tsv] if completed.call("contamination_screen")
    end
    required.all? do |filename|
      path = File.join(dir, filename)
      File.file?(path) && File.size?(path)
    end
  end
end
