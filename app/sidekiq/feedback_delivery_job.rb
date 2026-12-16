# Emails one Contact-page message to FEEDBACK_TO and records when it went.
# A failed delivery raises, so Sidekiq retries it; the message stays unsent in
# the table meanwhile, and `rake feedback:deliver` sends whatever is left.
class FeedbackDeliveryJob
  include Sidekiq::Job
  sidekiq_options queue: :default

  def perform(message_id)
    message = FeedbackMessage.find_by(id: message_id)
    return if message.nil? || message.emailed_at.present?

    FeedbackMailer.received(message).deliver_now
    message.update!(emailed_at: Time.current)
  end
end
