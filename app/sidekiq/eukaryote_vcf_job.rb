class EukaryoteVcfJob
  include Sidekiq::Job
  include SubmissionWorker
  sidekiq_options queue: :vcf_processing, retry: 1

  def perform(job_id)
    job = Job.find_by!(job_id: job_id, job_type: :eukaryote_vcf)
    return if job.completed?

    job.update!(status: :running, started_at: Time.current, completed_at: nil,
                error_message: nil, progress: 5, current_step: "Checking variant reference")
    bundle = job.variant_reference_bundle
    unless bundle&.usable?
      # Final: the bundle was usable when the file was submitted and has since
      # been withdrawn or is being rebuilt, and asking again a few seconds later
      # finds it the same.
      return job.update!(status: :failed, completed_at: Time.current,
                         current_step: "Variant reference unavailable",
                         error_message: "The selected variant reference became unavailable before " \
                                        "this file could be annotated.")
    end

    result = BioServiceClient.process_eukaryote_vcf(job)
    JobResultFinalizer.new(job, result).finalize!
  rescue => e
    record_unexpected!(job, e)
  end
end
