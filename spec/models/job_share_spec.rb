require "rails_helper"

RSpec.describe JobShare, type: :model do
  let(:finished_at) { 1.day.ago }
  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed, completed_at: finished_at)
  end

  describe ".issue!" do
    it "stores only a digest of a 256-bit token" do
      share, token = described_class.issue!(job)

      expect(Base64.urlsafe_decode64(token)).to have_attributes(bytesize: 32)
      expect(share.token_digest).to eq(Digest::SHA256.hexdigest(token))
      expect(share.attributes.values).not_to include(token)
    end

    it "removes the old permission when it creates a replacement" do
      old_share, = described_class.issue!(job)
      new_share, = described_class.issue!(job)

      expect(described_class.exists?(old_share.id)).to be(false)
      expect(new_share).to be_active
      expect(job.job_shares.count).to eq(1)
    end

    it "never expires later than the submission" do
      retention_expiry = JobRetention.expires_at(job)
      share, = described_class.issue!(job)

      expect(share.expires_at).to be_within(1.second).of(retention_expiry)
    end

    it "shares an other-eukaryote VCF result like a human one" do
      eukaryote = Job.create!(job_type: :eukaryote_vcf, status: :completed, completed_at: finished_at)

      share, token = described_class.issue!(eukaryote)

      expect(share).to be_active
      expect(described_class.find_active_by_token(token)).to eq(share)
    end

    it "refuses unfinished, reference, public-example, and already-expired jobs" do
      running = Job.create!(job_type: :file, status: :running)
      reference = Job.create!(job_type: :reference, status: :completed, completed_at: Time.current)
      expired = Job.create!(job_type: :file, status: :completed, completed_at: 8.days.ago)
      allow(ExampleResult).to receive(:public_job?).and_call_original
      allow(ExampleResult).to receive(:public_job?).with(job).and_return(true)

      [ running, reference, expired, job ].each do |unshareable|
        expect { described_class.issue!(unshareable) }
          .to raise_error(JobShare::NotShareable)
      end
    end
  end

  describe ".find_active_by_token" do
    it "finds a valid link and rejects a wrong, expired, or revoked link" do
      share, token = described_class.issue!(job)
      expect(described_class.find_active_by_token(token)).to eq(share)
      expect(described_class.find_active_by_token("wrong")).to be_nil

      share.update!(expires_at: 1.second.ago)
      expect(described_class.find_active_by_token(token)).to be_nil

      share.update!(expires_at: 1.day.from_now, revoked_at: Time.current)
      expect(described_class.find_active_by_token(token)).to be_nil
    end
  end
end
