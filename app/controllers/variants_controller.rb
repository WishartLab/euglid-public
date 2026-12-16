class VariantsController < ApplicationController
  def show
    @job_id = params[:job_id]
    @job = Job.find_by(job_id: @job_id)
    # One message for "no such job", "deleted" and "not yours" alike: the results
    # page is the widest read on the variant surface, and a distinguishable message
    # would let anyone walk the job_id space to learn which ids are real. The
    # message names each cause instead (JobAuthorization#job_unavailable_message).
    return redirect_to root_path, alert: job_unavailable_message unless authorized_for_job?(@job)
    # A bookmarked or shared results address of a job still queued or running.
    return redirect_to job_status_path(@job.job_id) unless @job.results_ready?
    # A sample submission that replayed a stored run opens that run.
    return redirect_to_stored_run(@job, :variant_path) if SampleReplay.replay?(@job)

    @shareable = authorized_to_manage_job?(@job) && JobShare.shareable?(@job)
    # A published example is there to be tried, so its visitors may filter it
    # (a saved filter is a database row, capped per job); exporting a filtered
    # VCF writes files and stays with the submitter.
    @can_export = authorized_to_manage_job?(@job)
    @can_filter = @can_export || PublicResults.public_job?(@job)
    protect_job_response!

    # Chosen by data, not by date. Every new upload takes the canonical path, but
    # jobs predating it have no analysis_run — and CanonicalVariantResults would
    # render an empty shell for them rather than the ClinVar/CGView artifacts
    # those jobs actually produced.
    @canonical = AnalysisRun.exists?(job_id: @job.id)
  end
end
