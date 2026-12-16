# Gives an other-eukaryote result published as JSON pages (manifest schema 1) its
# Parquet tables, in place, on the pipeline host. The annotation is not rerun. Queued
# by the first read of such a result, and by `rake variants:eukaryote:upgrade_results`.
class EukaryoteResultUpgradeJob
  include Sidekiq::Job
  sidekiq_options queue: :vcf_processing, retry: 1

  LOCK_TTL = 2.hours

  def self.lock_key(job)
    "eukaryote-result-upgrade:#{job.id}"
  end

  # Many page requests notice the same old result at once; queue one upgrade. The
  # lock expires, so a failed upgrade is tried again by a later read.
  def self.enqueue_once(job)
    return false unless Rails.cache.write(lock_key(job), true, unless_exist: true, expires_in: LOCK_TTL)

    perform_async(job.job_id)
    true
  end

  def perform(job_id)
    job = Job.find_by!(job_id: job_id, job_type: :eukaryote_vcf)
    return unless job.completed? && job.variant_manifest_path.present?

    artifacts = EukaryoteVariantArtifacts.new(job)
    return if artifacts.upgraded?

    result = BioServiceClient.upgrade_eukaryote_result(job)
    raise BioServiceClient::Error, result["error"] unless result["success"]

    EukaryoteVariantArtifacts.new(job).validate_manifest!(result.fetch("manifest_path"))
    Rails.cache.delete(self.class.lock_key(job))
  end
end
