# A message sent with the form on the Contact page (FeedbackMessagesController).
#
# It is stored first, so nothing is lost while mail is down or not configured,
# then emailed to FEEDBACK_TO by FeedbackDeliveryJob, and deleted after
# `retention` by FeedbackCleanupJob. The recipients live in the environment,
# not here: this code is published (docs/SECURITY.md, "Feedback messages").
class FeedbackMessage < ApplicationRecord
  TOPICS = {
    "problem" => "Report a problem",
    "question" => "Ask a question",
    "suggestion" => "Suggest an improvement",
    "other" => "Something else"
  }.freeze
  BODY_LENGTH = 10..5_000
  NAME_LENGTH = 100

  belongs_to :user, optional: true

  normalizes :name, :email, with: ->(value) { value.to_s.strip.presence }
  normalizes :body, with: ->(value) { value.to_s.strip }

  validates :topic, inclusion: { in: TOPICS.keys, message: "must be one of the listed topics" }
  validates :body, length: { in: BODY_LENGTH }
  validates :name, length: { maximum: NAME_LENGTH }
  validates :email, length: { maximum: 254 }, format: { with: URI::MailTo::EMAIL_REGEXP }, allow_nil: true

  scope :unsent, -> { where(emailed_at: nil) }
  scope :expired, -> { where(created_at: ...retention.ago) }

  class << self
    def retention = ENV.fetch("FEEDBACK_RETENTION_DAYS", 365).to_i.clamp(1, 3_650).days

    def recipients = ENV.fetch("FEEDBACK_TO", "").split(",").map(&:strip).reject(&:blank?)

    # Whether a new message is emailed now. Production delivers only with an
    # SMTP server configured (config/environments/production.rb).
    def mail_configured? = recipients.any? && ActionMailer::Base.perform_deliveries
  end

  def topic_label = TOPICS.fetch(topic, topic)
end
