class Api::Internal::BaseController < ActionController::API
  before_action :authenticate_bio_service!

  private

  def authenticate_bio_service!
    expected = ENV.fetch("BIO_SERVICE_SECRET", nil)
    provided = request.headers["X-Bio-Service-Secret"]
    return if expected.present? && ActiveSupport::SecurityUtils.secure_compare(expected.to_s, provided.to_s)

    render json: { error: "unauthorized" }, status: :unauthorized
  end

  def render_error(message, status: :bad_request)
    render json: { error: message }, status: status
  end
end
