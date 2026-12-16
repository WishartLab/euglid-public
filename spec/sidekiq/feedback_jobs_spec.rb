require "rails_helper"

RSpec.describe "Feedback jobs" do
  before { allow(FeedbackMessage).to receive(:recipients).and_return([ "team@example.org" ]) }

  let!(:message) { FeedbackMessage.create!(topic: "question", body: "Where are the downloads?") }

  describe FeedbackDeliveryJob do
    it "emails the message once and records when" do
      expect { described_class.new.perform(message.id) }.to change { ActionMailer::Base.deliveries.size }.by(1)
      expect(message.reload.emailed_at).to be_present

      expect { described_class.new.perform(message.id) }.not_to(change { ActionMailer::Base.deliveries.size })
    end

    it "leaves the message unsent when delivery fails, so Sidekiq retries" do
      allow(FeedbackMailer).to receive(:received).and_raise(Net::SMTPServerBusy, "try later")

      expect { described_class.new.perform(message.id) }.to raise_error(Net::SMTPServerBusy)
      expect(message.reload.emailed_at).to be_nil
    end

    it "does nothing for a message already deleted" do
      expect { described_class.new.perform(0) }.not_to raise_error
    end
  end

  describe FeedbackCleanupJob do
    it "deletes messages past the retention period only" do
      message.update_column(:created_at, (FeedbackMessage.retention + 1.day).ago)
      recent = FeedbackMessage.create!(topic: "other", body: "A recent message.")

      described_class.new.perform

      expect(FeedbackMessage.all).to contain_exactly(recent)
    end
  end
end
