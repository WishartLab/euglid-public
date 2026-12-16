# HTML job status page (React mount). JSON job APIs live in Api::JobsController.
class JobsController < ApplicationController
  # GET /jobs/:job_id
  def show
    @job_id = params[:job_id].to_s
    return redirect_to root_path, alert: "Invalid job" if @job_id.blank?

    @job = Job.find_by(job_id: @job_id)
    return redirect_to root_path, alert: job_unavailable_message unless authorized_for_job?(@job)

    protect_job_response!
  end
end
