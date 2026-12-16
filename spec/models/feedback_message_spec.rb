require "rails_helper"

RSpec.describe FeedbackMessage do
  def message(**attributes)
    described_class.new({ topic: "question", body: "How do I read the map?" }.merge(attributes))
  end

  it "needs a listed topic and a message of 10 to 5,000 characters" do
    expect(message).to be_valid
    expect(message(topic: "spam")).not_to be_valid
    expect(message(body: "short")).not_to be_valid
    expect(message(body: "x" * 5_001)).not_to be_valid
  end

  it "keeps a name and an email only when given, and checks the email" do
    blank = message(name: "  ", email: "")
    expect(blank).to be_valid
    expect([ blank.name, blank.email ]).to eq([ nil, nil ])

    expect(message(email: " reader@example.org ").tap(&:valid?).email).to eq("reader@example.org")
    expect(message(email: "not an address")).not_to be_valid
    expect(message(name: "n" * 101)).not_to be_valid
  end

  it "reads its recipients and retention from the environment" do
    allow(ENV).to receive(:fetch).and_call_original
    allow(ENV).to receive(:fetch).with("FEEDBACK_TO", "").and_return(" a@example.org, ,b@example.org ")
    allow(ENV).to receive(:fetch).with("FEEDBACK_RETENTION_DAYS", 365).and_return("30")

    expect(described_class.recipients).to eq(%w[a@example.org b@example.org])
    expect(described_class.retention).to eq(30.days)
  end

  it "is emailed only with recipients configured" do
    allow(described_class).to receive(:recipients).and_return([])
    expect(described_class.mail_configured?).to be(false)

    allow(described_class).to receive(:recipients).and_return([ "team@example.org" ])
    expect(described_class.mail_configured?).to be(true)
  end

  it "expires after the retention period" do
    old = message.tap { |m| m.created_at = 366.days.ago }.tap(&:save!)
    recent = message.tap(&:save!)

    expect(described_class.expired).to contain_exactly(old)
    expect(described_class.unsent).to contain_exactly(old, recent)
  end
end
