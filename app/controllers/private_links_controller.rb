# The submitter's private link to an anonymous submission (JobPrivateLink).
#
# Like a share link, the token lives after `#`, which browsers never send, so it
# stays out of access logs; the bootstrap page strips it from history and posts it
# here under a filtered parameter name. ApplicationController rather than
# Api::BaseController, to keep CSRF protection on the exchange.
class PrivateLinksController < ApplicationController
  before_action :protect_job_response!

  # GET /jobs/:job_id/private_link
  def show
    job = Job.find_by(job_id: params[:job_id])
    unless authorized_to_manage_job?(job)
      return render json: { error: "Not authorized for this job" }, status: :forbidden
    end
    return render json: { available: false } unless JobPrivateLink.available?(job)

    render json: { available: true, path: open_submission_path(anchor: JobPrivateLink.token(job)) }
  end

  # GET /open
  def open
  end

  # POST /open/access
  def access
    job = JobPrivateLink.find(params[:token])
    unless job
      return render json: { error: "This private link is not valid, or its submission has been deleted." },
                    status: :not_found
    end

    job_link_access.grant!(job)
    render json: { path: job.completed? ? result_path_for(job) : job_status_path(job.job_id) }
  end
end
