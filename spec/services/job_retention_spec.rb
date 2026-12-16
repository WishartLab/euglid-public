require "rails_helper"

RSpec.describe JobRetention do
  def job(user: nil, completed_at: 1.hour.ago)
    Job.new(job_type: :vcf_file, status: :completed, user_id: user&.id, completed_at: completed_at)
  end

  let(:user) { User.create!(email: "r@example.test", password: "correct-horse-battery-staple") }

  describe ".expires_at" do
    it "is a week after an anonymous job finished" do
      finished = 2.days.ago
      expect(described_class.expires_at(job(completed_at: finished)))
        .to be_within(1.second).of(finished + 7.days)
    end

    it "is the longer window for a signed-in job" do
      finished = 2.days.ago
      expect(described_class.expires_at(job(user: user, completed_at: finished)))
        .to be_within(1.second).of(finished + 30.days)
    end

    # Nothing running is ever removed, so there is no date to show for it.
    it "is nil while the job has not finished" do
      expect(described_class.expires_at(job(completed_at: nil))).to be_nil
    end

    it "is nil when the window is disabled" do
      allow(described_class).to receive(:anonymous_window).and_return(nil)

      expect(described_class.expires_at(job)).to be_nil
    end

    it "is nil for a published example result" do
      published = job
      allow(ExampleResult).to receive(:public_job?).with(published).and_return(true)

      expect(described_class.expires_at(published)).to be_nil
    end
  end

  describe "the windows" do
    it "reads days from the environment" do
      allow(ENV).to receive(:fetch).and_call_original
      allow(ENV).to receive(:fetch).with("ANONYMOUS_JOB_RETENTION_DAYS", 7).and_return("3")

      expect(described_class.anonymous_window).to eq(3.days)
    end

    # nil, not 0.days: a caller doing `completed_at + window` on zero would
    # expire everything the instant it finished, which is the opposite of "keep".
    it "is nil rather than zero when switched off" do
      allow(ENV).to receive(:fetch).and_call_original
      allow(ENV).to receive(:fetch).with("ACCOUNT_JOB_RETENTION_DAYS", 30).and_return("0")

      expect(described_class.account_window).to be_nil
    end
  end

  describe ".sentence" do
    it "states both configured windows" do
      expect(described_class.sentence).to eq("Results are kept for 7 days, or 30 days for a signed-in account.")
    end

    it "follows the environment" do
      allow(ENV).to receive(:fetch).and_call_original
      allow(ENV).to receive(:fetch).with("ANONYMOUS_JOB_RETENTION_DAYS", 7).and_return("180")
      allow(ENV).to receive(:fetch).with("ACCOUNT_JOB_RETENTION_DAYS", 30).and_return("180")

      expect(described_class.sentence).to eq("Results are kept for 180 days.")
    end

    it "says indefinitely for a disabled window" do
      allow(described_class).to receive(:account_window).and_return(nil)

      expect(described_class.sentence).to eq("Results are kept for 7 days, or indefinitely for a signed-in account.")
    end
  end
end
