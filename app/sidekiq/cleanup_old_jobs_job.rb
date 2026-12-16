class CleanupOldJobsJob
  include Sidekiq::Job
  sidekiq_options queue: :low, retry: 0

  # Two sweeps, because the two kinds of submission are owned differently — see
  # JobRetention for the reasoning and the environment overrides.
  def perform
    SubmissionDeletion.resume!

    reaped = {
      anonymous: reap!(Job.where(user_id: nil), JobRetention.anonymous_window),
      account: reap!(Job.where.not(user_id: nil), JobRetention.account_window)
    }

    logger.info("Cleaned up #{reaped[:anonymous]} anonymous and #{reaped[:account]} account " \
                "job(s) and their uploads " \
                "(anonymous #{describe(JobRetention.anonymous_window)}, " \
                "account #{describe(JobRetention.account_window)})")
  end

  private

  def reap!(relation, window)
    return 0 if window.nil?

    # Only finished work, and dated from when it finished.
    #
    # Both halves are load-bearing. `completed_at` is null while a job runs, so
    # the date alone already excludes work in progress — but a job that failed and
    # was re-run keeps its old completed_at unless the retry path clears it, and
    # then only the status check stands between a live run and deletion.
    #
    # Cancelled is included: #cancel removes the upload immediately but leaves the
    # row, so without this they are the one class of submission that accumulates
    # forever.
    # Published examples are the immutable shared demos behind the form links,
    # and stored sample runs are what unchanged sample submissions open
    # (SampleReplay), not abandoned submissions. Both survive the sweeps.
    scope = relation.where.not(job_id: ExampleResult.public_job_ids)
                    .where(sample_stored: false)
                    .where(status: [ :completed, :failed, :cancelled ])
                    .where(completed_at: ...window.ago)
                    # Helixer may still be reading the upload. It is kept
                    # until the prediction ends, which a Helixer service out
                    # of reach or a run past its limit also does.
                    .where.not(id: HelixerPrediction.active.select(:job_id))

    # Remove each job's upload directory before dropping the rows. A plain
    # delete_all orphans the files: nothing else knows the directory belongs to
    # a job once its row is gone.
    #
    # The database cascades the rest — analysis_runs and, through them,
    # run_variants, variant_calls, allele_annotations, samples and passes. Alleles
    # are global and deduplicated across runs, so they are deliberately not
    # reachable by any of those cascades.
    scope.find_each { |job| JobArtifacts.remove!(job) }
    scope.delete_all
  end

  def describe(window) = window.nil? ? "retained" : "older than #{window.inspect}"
end
