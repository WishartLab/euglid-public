class VcfUploadJob
  include Sidekiq::Job
  sidekiq_options queue: :vcf_processing, retry: 1

  def perform(job_id)
    job = Job.find_by(job_id: job_id)
    return logger.error("Job #{job_id} not found") unless job

    job.update!(status: :running, started_at: Time.current,
                current_step: "Processing VCF file")
    logger.info("VCF upload job #{job_id}: #{job.genome_filename}")

    result = BioServiceClient.post(
      "/process/vcf",
      {
        job_id: job.job_id,
        vcf_file_path: job.genome_file_path
      }
    )

    if result["success"]
      job.update!(
        status: :completed,
        progress: 100,
        current_step: "Complete",
        completed_at: Time.current
      )
      logger.info("VCF upload job #{job_id} completed")
    else
      job.update!(status: :failed,
                  error_message: result["error"].to_s.truncate(1000),
                  completed_at: Time.current)
    end
  rescue BioServiceClient::Unavailable => e
    job&.update!(status: :failed, error_message: e.message, completed_at: Time.current)
  rescue => e
    job&.update!(status: :failed,
                 error_message: "#{e.class}: #{e.message}",
                 completed_at: Time.current)
    raise
  end
end
