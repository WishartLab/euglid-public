# The email a Contact-page message becomes (FeedbackDeliveryJob). Replying to
# it answers the sender when they gave an address.
class FeedbackMailer < ApplicationMailer
  def received(message)
    @message = message
    mail(
      to: FeedbackMessage.recipients,
      reply_to: message.email,
      subject: "EUGLID feedback: #{message.topic_label}"
    )
  end
end
