# HTML job status page (React mount). JSON job APIs live in Api::JobsController.
class JobsController < ApplicationController
  # DELETE /jobs/:job_id
  #
  # "Delete now": a finished submission, its files and its results, without
  # waiting for the retention timer. Here rather than under /api because it must
  # keep Rails' CSRF protection, as creating a share link does.
  def destroy
    protect_job_response!
    job = Job.find_by(job_id: params[:job_id])
    unless authorized_to_manage_job?(job)
      return render json: { error: "Not authorized for this job" }, status: :forbidden
    end
    # Even for an administrator: the site's example buttons open it, and deleting
    # a stored sample run would take every submission that opened it along.
    if PublicResults.public_job?(job)
      return render json: { error: "This is one of EUGLID's public examples or stored sample runs, so it cannot be deleted here." },
                    status: :forbidden
    end
    if job.active?
      return render json: { error: "This submission is still running. It can be deleted once it has finished." },
                    status: :conflict
    end

    SubmissionDeletion.request!(job)
    head :no_content
  rescue SubmissionDeletion::FilesRemain => e
    Rails.logger.error("Delete now: #{e.message}")
    render json: { error: "The files could not be deleted, so nothing was changed. Please try again, or contact us." },
           status: :internal_server_error
  end

  # GET /jobs/:job_id
  def show
    @job_id = params[:job_id].to_s
    return redirect_to root_path, alert: "Invalid job" if @job_id.blank?

    @job = Job.find_by(job_id: @job_id)
    return redirect_to root_path, alert: job_unavailable_message unless authorized_for_job?(@job)

    @owner = authorized_to_manage_job?(@job) && !PublicResults.public_job?(@job)
    protect_job_response!
  end
end
