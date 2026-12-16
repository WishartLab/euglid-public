# Finalizes a Job from a bioservice PipelineResult hash: persists any genome
# payload and flips the Job to completed / failed.
#
# Shared by the two completion paths:
#   * the synchronous Sidekiq worker (FileAnnotationJob) for Track-A / VCF results
#   * the async de novo completion callback (Api::Internal::JobsController#complete)
#
# `result` is a String-keyed Hash (Faraday response body or parsed JSON body).
class JobResultFinalizer
  # Flip a job to "matched reference X" and queue its comparison.
  #
  # Shared with ReferenceSelection, which selects for browser submissions and
  # must land the row in exactly the same state as an ungated match — if the
  # two drifted, a browser submission would render differently from one sent
  # by a rake task.
  def self.apply_reference_match!(job, accession:, similarity_score:, step: nil)
    job.update!(
      # Selecting a reference is not completion: the user-facing result is the
      # comparison JSON, which ReferenceComparisonJob still has to build.
      status: :running,
      progress: 60,
      current_step: step || "Reference selected — preparing comparison",
      result_accession: accession,
      similarity_score: similarity_score,
      comparison_status: "pending",
      reference_details: ReferenceGenomeSummary.for_accession(accession),
      completed_at: nil
    )
    # Enqueued after the row commits so the worker sees the pending state (and
    # result_accession) it needs.
    SubmissionRunReceipt.event(job, "reference_selected")
    SubmissionRunReceipt.event(job, "comparison_enqueued")
    ReferenceComparisonJob.perform_async(job.job_id)
    # Helixer starts beside the comparison, as a Hugging Face Job, and fills in
    # when it finishes; it never holds up or fails the comparison.
    HelixerPrediction.start!(job)
  end

  def initialize(job, result)
    @job    = job
    @result = result || {}
  end

  def finalize!
    if @result["success"]
      if @job.eukaryote_vcf?
        manifest = @result.fetch("artifacts").fetch("eukaryote_manifest")
        EukaryoteVariantArtifacts.new(@job).validate_manifest!(manifest)
        @job.variant_manifest_path = manifest
      end
      persist_genome
      matched = reference_match?

      # A browser job answered with a plain match — an older bioservice
      # mid-deploy, which ignored `precheck`. Selected through the same path as
      # a ranking, so its precheck_state still leaves "scanning".
      return ReferenceSelection.from_match(@job, @result).select! if matched && @job.awaiting_precheck?

      if matched
        self.class.apply_reference_match!(
          @job,
          accession: @result["accession"],
          similarity_score: @result["similarity_score"]
        )
      else
        @job.update!(
          status: :completed,
          progress: 100,
          current_step: "Complete",
          result_accession: @result["accession"],
          completed_at: Time.current
        )
      end
    else
      @job.update!(
        status: :failed,
        error_message: @result["error"].to_s.truncate(1000),
        completed_at: Time.current
      )
    end
    @job
  end

  private

  # Only the de novo / reference paths carry a genome payload; Track-A matches
  # return `genome: null` (the reference is already persisted) and skip this.
  def persist_genome
    return unless @result["genome"] || @result["chromosomes"].present?

    PipelineResultPersister.new(@result).persist!
  end

  # A Track-A reference match: a `file` upload (with a genome file on disk) that
  # resolved to an existing reference (no genome payload, an accession present).
  # These get a background minimap2 comparison against the matched reference.
  def reference_match?
    @result["success"] &&
      @result["genome"].blank? &&
      @result["chromosomes"].blank? &&
      @result["accession"].present? &&
      @job.job_type == "file" &&
      @job.genome_file_path.present?
  end
end
