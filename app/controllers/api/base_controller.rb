class Api::BaseController < ApplicationController
  skip_before_action :verify_authenticity_token
  before_action :set_default_format
  private
  def set_default_format
    request.format = :json unless params[:format]
  end
  def render_error(message, status: :bad_request)
    render json: { error: message }, status: status
  end
  def render_not_found(resource = "Resource")
    render json: { error: "#{resource} not found" }, status: :not_found
  end

  # Guard for every read over a job's data. Answers 404 for both "no such job"
  # and "not yours", deliberately: a 403 would confirm that a job exists at the
  # id the caller guessed, and job_id is only 48 bits. See JobAuthorization.
  def authorize_job_read!(job)
    if authorized_for_job?(job)
      protect_job_response!
      return true
    end

    render_not_found("Job")
    false
  end
end
