require "rails_helper"

RSpec.describe SubmissionQueue do
  describe "a FASTA comparison" do
    let(:job) do
      Job.create!(job_type: :file, status: :running, comparison_status: "running",
                  result_accession: "GCF_000146045.2")
    end

    it "is as far back as the pipeline host last counted" do
      job.update!(comparison_queue_ahead: 3)
      expect(described_class.ahead(job)).to eq(3)
    end

    it "has no place before it is queued on the host or once it runs there" do
      expect(described_class.ahead(job)).to be_nil
    end

    it "has no place once the job finishes, whatever was last counted" do
      job.update!(comparison_queue_ahead: 1, status: :completed, comparison_status: "completed")
      expect(described_class.ahead(job)).to be_nil
    end
  end

  describe "a VCF" do
    def submit(job_type, status, at)
      Job.create!(job_type: job_type, status: status, created_at: at)
    end

    it "waits behind the variant submissions running or queued before it" do
      submit(:vcf_file, :running, 3.hours.ago)
      submit(:eukaryote_vcf, :queued, 2.hours.ago)
      mine = submit(:annotated_table, :queued, 1.hour.ago)
      submit(:vcf_file, :queued, 30.minutes.ago)
      submit(:vcf_file, :completed, 4.hours.ago)
      submit(:file, :running, 5.hours.ago)

      expect(described_class.ahead(mine)).to eq(2)
    end

    it "is next when nothing is ahead of it" do
      mine = submit(:vcf_file, :queued, 1.minute.ago)
      expect(described_class.ahead(mine)).to eq(0)
    end

    it "has no place once it runs" do
      mine = submit(:vcf_file, :running, 1.minute.ago)
      expect(described_class.ahead(mine)).to be_nil
    end
  end

  describe "what a waiting VCF waits for" do
    let(:now) { Time.zone.parse("2026-12-16 12:00:00") }

    # Finished runs of a kind, each `minutes` long, ending in the last day.
    def finished(job_type, *minutes)
      minutes.each_with_index do |length, i|
        done = now - (i + 1).hours
        Job.create!(job_type: job_type, status: :completed, started_at: done - length.minutes, completed_at: done)
      end
    end

    it "names the kind running and when it started, and estimates the wait from recent runs" do
      finished(:vcf_file, 3, 4, 5)
      finished(:eukaryote_vcf, 2, 2, 8)
      started = now - 1.minute
      Job.create!(job_type: :vcf_file, status: :running, started_at: started, created_at: now - 2.minutes)
      Job.create!(job_type: :eukaryote_vcf, status: :queued, created_at: now - 90.seconds)
      mine = Job.create!(job_type: :eukaryote_vcf, status: :queued, created_at: now - 1.minute)

      wait = described_class.variant_wait(mine, now: now)
      expect(wait[:running]).to eq([ { kind: "human VCF", started_at: started.iso8601 } ])
      expect(wait[:running_longer_than_usual]).to be(false)
      # 4 min typical less 1 min run so far, then the queued one's 2 min.
      expect(wait[:estimate_seconds]).to eq(3.minutes + 2.minutes)
      expect(wait[:run_seconds]).to eq(2.minutes)
    end

    it "gives no estimate once the one running has gone past its kind's typical time" do
      finished(:vcf_file, 3, 4, 5)
      Job.create!(job_type: :vcf_file, status: :running, started_at: now - 25.minutes, created_at: now - 30.minutes)
      mine = Job.create!(job_type: :vcf_file, status: :queued, created_at: now - 20.minutes)

      wait = described_class.variant_wait(mine, now: now)
      expect(wait[:running_longer_than_usual]).to be(true)
      expect(wait[:estimate_seconds]).to be_nil
      expect(wait[:run_seconds]).to eq(4.minutes)
    end

    it "gives no estimate for a kind with too few finished runs, and none for a job that is not waiting" do
      finished(:vcf_file, 3, 4)
      Job.create!(job_type: :vcf_file, status: :running, started_at: now - 1.minute, created_at: now - 1.minute)
      mine = Job.create!(job_type: :vcf_file, status: :queued, created_at: now)

      expect(described_class.variant_wait(mine, now: now)).to include(estimate_seconds: nil, run_seconds: nil)
      expect(described_class.variant_wait(Job.create!(job_type: :vcf_file, status: :running), now: now)).to be_nil
      expect(described_class.variant_wait(Job.create!(job_type: :file, status: :queued), now: now)).to be_nil
    end

    it "is next, with nothing to wait for, when the queue ahead is empty" do
      finished(:vcf_file, 3, 4, 5)
      mine = Job.create!(job_type: :vcf_file, status: :queued, created_at: now)
      expect(described_class.variant_wait(mine, now: now))
        .to eq(running: [], running_longer_than_usual: false, estimate_seconds: 0, run_seconds: 240)
    end
  end

  it "gives other submissions no place" do
    expect(described_class.ahead(Job.create!(job_type: :file, status: :queued))).to be_nil
    expect(described_class.ahead(Job.create!(job_type: :reference, status: :queued))).to be_nil
  end
end
