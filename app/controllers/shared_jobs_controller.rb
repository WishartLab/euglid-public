# The bearer token lives after `#` in the share URL. Browsers do not send URL
# fragments in HTTP requests, so it never reaches reverse-proxy access logs.
# The small bootstrap page removes it from browser history, then posts it here
# under a filtered parameter name to obtain the encrypted, read-only session.
class SharedJobsController < ApplicationController
  def show
    protect_job_response!
  end

  def access
    protect_job_response!
    share = JobShare.find_active_by_token(params[:token])
    unless share
      return render json: { error: "That share link is invalid or has expired." },
                    status: :not_found
    end

    JobShareAccess.new(cookies).grant!(share)
    render json: { path: destination_for(share.job) }
  end

  private

  def destination_for(job)
    if job.file?
      results_path(job.job_id)
    else
      variant_path(job.job_id)
    end
  end
end
