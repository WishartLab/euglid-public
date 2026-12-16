class Admin::JobsController < ApplicationController
  before_action :require_admin!

  def index
    @jobs = Job.recent.limit(100)
    @jobs = @jobs.where(status: params[:status]) if params[:status].present?
  end

  # POST /admin/jobs/clear_queued
  #
  # Admin-only and CSRF-protected (this controller inherits ApplicationController's
  # forgery protection, unlike the token-less /api tree). Removes every queued
  # job AND its on-disk upload directory, so clearing the queue doesn't orphan
  # multi-hundred-MB uploads under data/uploads/ (a plain delete_all would leak
  # them).
  def clear_queued
    cleared = 0
    failed = 0

    # Delete exactly the rows visited here. Re-running a relation-level
    # delete_all after the scan could catch a newly queued job whose upload
    # directory was never removed.
    Job.where(status: :queued).find_each do |job|
      job.with_lock do
        next unless job.queued?

        if remove_job_artifacts(job)
          job.delete
          cleared += 1
        else
          failed += 1
        end
      end
    end

    message = "Cleared #{cleared} queued jobs"
    message += "; #{failed} left in place because cleanup could not be verified" if failed.positive?
    render json: { message: message, cleared: cleared, failed: failed }
  end

  private

  # Delete a job's on-disk upload directory, if any. The expanded parent must be
  # an uploads root (JobArtifacts.upload_roots) and the directory name must match the job id.
  # If either check fails, keep the row so an administrator can investigate it.
  def remove_job_artifacts(job)
    path = job.genome_file_path
    return true if path.blank?

    dir = Pathname.new(File.dirname(path)).expand_path
    unless JobArtifacts.upload_roots.include?(dir.parent) && dir.basename.to_s == job.job_id
      Rails.logger.error("clear_queued: refused unsafe path #{path.inspect} for #{job.job_id}")
      return false
    end

    FileUtils.rm_rf(dir)
    !dir.exist?
  rescue => e
    Rails.logger.warn("clear_queued: could not remove #{path.inspect} for #{job.job_id}: #{e.message}")
    false
  end
end
