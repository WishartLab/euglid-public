class ReferenceGenomeJob
  include Sidekiq::Job
  include SubmissionWorker
  sidekiq_options queue: :genome_processing, retry: 1

  # `paired_accession` is passed as a job argument rather than read from the
  # Job row because the `jobs` table has no such column. Web UI submissions
  # enqueue with a single argument (no paired assembly); the genomes rake tasks
  # pass one through when the CSV / PAIRED= env supplies a fallback assembly.
  def perform(job_id, paired_accession = nil)
    job = Job.find_by(job_id: job_id)
    return logger.error("Job #{job_id} not found") unless job

    job.update!(status: :running, started_at: Time.current,
                current_step: "Starting reference genome build")
    logger.info("Reference genome job #{job_id} -> #{job.reference_accession}")

    result = BioServiceClient.post(
      "/process/reference-genome",
      {
        job_id: job.job_id,
        accession: job.reference_accession,
        paired_accession: paired_accession
      },
      url: BioServiceClient.pipeline_url
    )

    if result["skipped"]
      # A deliberate refusal (e.g. assembly level not eligible), not a failure.
      # Mark the existing genome row so the bulk task won't keep retrying it.
      Genome.where(accession_number: job.reference_accession)
            .update_all(status: "ineligible", message: result["error"], updated_at: Time.current)
      job.update!(status: :cancelled, current_step: "Skipped",
                  error_message: result["error"].to_s.truncate(1000),
                  completed_at: Time.current)
      logger.info("Reference genome job #{job_id} skipped: #{result['error']}")
    elsif result["success"]
      genome = PipelineResultPersister.new(result).persist!
      job.update!(
        status: :completed,
        progress: 100,
        current_step: "Complete",
        result_accession: result["accession"],
        completed_at: Time.current
      )
      logger.info("Reference genome job #{job_id} completed: #{result['accession']}")
      if genome&.id
        RegulatoryEnrichmentJob.perform_async(genome.id)
        GenomeOtherNamesJob.perform_async(genome.id)
      end
    else
      job.update!(status: :failed,
                  error_message: result["error"].to_s.truncate(1000),
                  completed_at: Time.current)
      logger.error("Reference genome job #{job_id} failed: #{result['error']}")
    end
  rescue => e
    # An unreachable bioservice included: it is on our side, often a deploy
    # restarting it, and a retry a few seconds later usually finds it back.
    record_unexpected!(job, e)
  end
end
