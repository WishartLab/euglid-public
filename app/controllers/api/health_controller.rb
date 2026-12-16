class Api::HealthController < Api::BaseController
  def show
    render json: {
      status: "ok",
      version: "1.0",
      timestamp: Time.current.iso8601
    }
  end
end