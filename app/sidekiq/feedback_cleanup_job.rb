# Nightly: deletes Contact-page messages older than FeedbackMessage.retention,
# the period the privacy page states.
class FeedbackCleanupJob
  include Sidekiq::Job
  sidekiq_options queue: :low, retry: 0

  def perform
    deleted = FeedbackMessage.expired.delete_all
    logger.info("Deleted #{deleted} feedback message(s) older than #{FeedbackMessage.retention.inspect}")
  end
end
