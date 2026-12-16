require "rails_helper"

RSpec.describe Job do
  describe "the confirmation-gate predicates" do
    it "treats an ungated job as not gated at any stage" do
      job = Job.create!(job_type: :file)

      expect(job.precheck_state).to eq(Job::PRECHECK_NONE)
      expect(job.precheck_gated?).to be(false)
      expect(job.awaiting_precheck?).to be(false)
      expect(job.awaiting_confirmation?).to be(false)
    end

    it "counts a scanning job as gated and in flight, but not yet paused" do
      job = Job.create!(job_type: :file, precheck_state: Job::PRECHECK_SCANNING)

      expect(job.precheck_gated?).to be(true)
      expect(job.awaiting_precheck?).to be(true)
      expect(job.awaiting_confirmation?).to be(false)
    end

    it "counts a paused job as awaiting confirmation" do
      job = Job.create!(job_type: :file, precheck_state: Job::PRECHECK_AWAITING)

      expect(job.awaiting_precheck?).to be(true)
      expect(job.awaiting_confirmation?).to be(true)
    end

    it "stops treating a resolved job as in flight" do
      %w[auto_selected confirmed declined expired].each do |state|
        job = Job.create!(job_type: :file, precheck_state: state)

        expect(job.precheck_gated?).to be(true)
        expect(job.awaiting_precheck?).to be(false)
        expect(job.awaiting_confirmation?).to be(false)
      end
    end
  end

  describe ".awaiting_confirmation" do
    it "finds only the paused jobs" do
      paused   = Job.create!(job_type: :file, precheck_state: Job::PRECHECK_AWAITING)
      Job.create!(job_type: :file, precheck_state: Job::PRECHECK_SCANNING)
      Job.create!(job_type: :file)

      expect(Job.awaiting_confirmation).to contain_exactly(paused)
    end
  end

  describe "#upload_purged?" do
    it "is false until the FASTA has been reclaimed" do
      job = Job.create!(job_type: :file, genome_file_path: "/data/uploads/j/genome.fasta")
      expect(job.upload_purged?).to be(false)

      job.update!(upload_purged_at: Time.current)
      expect(job.upload_purged?).to be(true)
    end
  end

  describe "a parked job's status" do
    it "stays running so existing scopes keep behaving" do
      # The retired gate deliberately avoided a new job_status enum value: a 7th
      # value would be in neither .active nor .finished and would silently fall
      # through the throttle, the admin filters, and the reapers.
      job = Job.create!(job_type: :file, status: :running,
                        precheck_state: Job::PRECHECK_AWAITING)

      expect(Job.active).to include(job)
      expect(Job.finished).not_to include(job)
    end
  end
end
