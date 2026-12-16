class ResultsController < ApplicationController
  def show
    @job_id = params[:job_id]
    @job = Job.find_by(job_id: @job_id)
    return redirect_to root_path, alert: job_unavailable_message unless authorized_for_job?(@job)
    # A bookmarked or shared results address of a job still queued or running.
    return redirect_to job_status_path(@job.job_id) unless @job.results_ready?
    # A sample submission that replayed a stored run opens that run.
    return redirect_to_stored_run(@job, :results_path) if SampleReplay.replay?(@job)

    @shareable = authorized_to_manage_job?(@job) && JobShare.shareable?(@job)
    protect_job_response!
  end
end
