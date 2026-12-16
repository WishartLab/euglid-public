# POST /feedback: the Contact page's form (FeedbackForm.jsx).
#
# It inherits ApplicationController, not Api::BaseController, so Rails' CSRF
# protection stays on: only the site's own page posts here. Rack::Attack
# throttles it per client ("feedback/client"). A filled honeypot field gets the
# same answer as a real message and is dropped, so a script learns nothing.
class FeedbackMessagesController < ApplicationController
  def create
    return render(json: { ok: true }, status: :created) if params[:website].present?

    message = FeedbackMessage.new(feedback_params.merge(user: current_user))
    if message.save
      FeedbackDeliveryJob.perform_async(message.id) if FeedbackMessage.mail_configured?
      render json: { ok: true }, status: :created
    else
      render json: { errors: message.errors.full_messages }, status: :unprocessable_entity
    end
  end

  private

  def feedback_params
    params.require(:feedback).permit(:topic, :body, :name, :email)
  end
end
