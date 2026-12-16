# Owner controls for the single active share link on a submission.
#
# This intentionally inherits ApplicationController rather than Api::BaseController:
# creating and revoking bearer credentials must keep Rails' CSRF protection.
class JobSharesController < ApplicationController
  before_action :load_owned_job

  # GET /jobs/:job_id/share
  def show
    share = @job.job_shares.unrevoked.order(created_at: :desc)
                .detect(&:active?)
    render json: share_json(share)
  end

  # POST /jobs/:job_id/share
  def create
    share, raw_token = JobShare.issue!(@job)
    render json: share_json(share).merge(path: shared_job_path(anchor: raw_token)),
           status: :created
  rescue JobShare::NotShareable => e
    render json: { error: e.message }, status: :unprocessable_entity
  end

  # DELETE /jobs/:job_id/share
  def destroy
    now = Time.current
    @job.job_shares.unrevoked.update_all(revoked_at: now, updated_at: now)
    head :no_content
  end

  private

  def load_owned_job
    @job = Job.find_by(job_id: params[:job_id])
    if @job && authorized_to_manage_job?(@job)
      protect_job_response!
      return
    end

    render json: { error: "Not authorized for this job" }, status: :forbidden
  end

  def share_json(share)
    return { active: false } unless share

    {
      active: true,
      id: share.id,
      expires_at: share.expires_at.iso8601
    }
  end
end
