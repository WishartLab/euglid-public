require "rails_helper"

RSpec.describe FeedbackMailer do
  before { allow(FeedbackMessage).to receive(:recipients).and_return([ "team@example.org" ]) }

  it "sends the message to the team, with the sender as Reply-To" do
    message = FeedbackMessage.create!(topic: "suggestion", body: "Please add a dark theme.\nThanks!",
                                      name: "A. Reader", email: "reader@example.org")
    mail = described_class.received(message)

    expect(mail.to).to eq([ "team@example.org" ])
    expect(mail.reply_to).to eq([ "reader@example.org" ])
    expect(mail.subject).to eq("EUGLID feedback: Suggest an improvement")
    expect(mail.body.encoded).to include("From: A. Reader", "Please add a dark theme.", "Reply to this email to answer the sender.")
  end

  it "says when a message cannot be answered" do
    message = FeedbackMessage.create!(topic: "other", body: "Anonymous & <plain> text")
    mail = described_class.received(message)

    expect(mail.reply_to).to be_nil
    expect(mail.body.encoded).to include("cannot be answered by email", "Anonymous & <plain> text")
  end
end
