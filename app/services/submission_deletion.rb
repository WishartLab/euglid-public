# Deletes a finished submission because its submitter asked, ahead of the nightly
# sweep (JobRetention).
#
# Two steps, because a whole-genome trio is millions of rows and the delete that
# cascades through them outlasts a web request:
#
#   request!  while the submitter waits: the files go, and the row is stripped of
#             its owner, share links and everything typed or named by the submitter.
#             From here nobody but an administrator can open it.
#   finish!   in SubmissionDeletionJob, once nothing is running for it any more,
#             Helixer at Hugging Face included: the row goes, and the analysis
#             with it.
#
# The nightly sweep starts a second step that was lost again (resume!).
module SubmissionDeletion
  # The files could not be removed, so nothing else was touched.
  class FilesRemain < StandardError; end

  STEP = "Deleted by the submitter".freeze
  OVERDUE = 1.hour

  # What a row holds that came from the submitter. genome_file_path stays: the
  # server chose it, and it is how finish! finds the directory.
  SUBMITTED = {
    claim_digest: nil, user_id: nil, submitter_key: nil,
    genome_filename: nil, genome_accession: nil, rnaseq_filename: nil, phenotype_terms: [],
    pedigree: {}, pedigree_roles: {}, source_files: [], structural_files: [], mitochondrial_file: nil,
    scan_stats: nil, match_candidates: nil, error_message: nil, error_detail: nil, comparison_error: nil
  }.freeze

  module_function

  def request!(job)
    # A comparison cancelled moments ago may still be reading the upload on the
    # pipeline host and would recreate the directory: finish! waits for it.
    remove_files!(job) unless on_pipeline_host?(job)

    job.with_lock do
      job.job_shares.delete_all
      # completed_at is what the nightly sweep dates a row by.
      job.update!(**SUBMITTED, status: :cancelled, current_step: STEP,
                               completed_at: job.completed_at || Time.current)
    end
    enqueue_finish(job)
  end

  def requested?(job) = job.cancelled? && job.current_step == STEP

  # Again, not only for a comparison: whatever was still running when the files
  # were removed may have written one more. `delete_all` so the database does the
  # cascade; the rows are never loaded.
  def finish!(job)
    remove_files!(job)
    Job.where(id: job.id).delete_all
  end

  # Deletions whose second step is overdue: Redis was out of reach, or lost it.
  def resume!
    Job.where(status: :cancelled, current_step: STEP, updated_at: ...OVERDUE.ago)
       .find_each { |job| enqueue_finish(job) }
  end

  def on_pipeline_host?(job) = job.file? && job.cancelled? && job.comparison_status == "running"

  # The submission is already closed and its files gone, so a queue that cannot be
  # reached is not a failed deletion: the nightly sweep queues it again (resume!).
  def enqueue_finish(job)
    SubmissionDeletionJob.perform_async(job.job_id)
  rescue RedisClient::Error => e
    Rails.logger.error("Submission #{job.job_id}: deleted, but its rows wait for the nightly sweep (#{e.class}: #{e.message})")
  end
  private_class_method :enqueue_finish

  def remove_files!(job)
    JobArtifacts.remove!(job)
    dir = JobArtifacts.upload_dir(job)
    raise FilesRemain, "the upload directory of #{job.job_id} is still there" if dir && File.directory?(dir)
  end
  private_class_method :remove_files!
end
