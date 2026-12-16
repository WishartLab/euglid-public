require "rails_helper"

# Deleting a stranger's data on a timer is the least reversible thing this
# application does, so the boundaries matter more than the happy path: what is
# old enough, what is finished, who owns it, and what goes with it.
RSpec.describe CleanupOldJobsJob do
  def job(status:, finished_ago: nil, user: nil, **attrs)
    Job.create!(
      job_type: :vcf_file, status: status, user_id: user&.id,
      completed_at: finished_ago && finished_ago.ago, **attrs
    )
  end

  let(:user) { User.create!(email: "keeper@example.test", password: "correct-horse-battery-staple") }

  before { allow(JobArtifacts).to receive(:remove!).and_return(true) }

  describe "anonymous submissions" do
    it "removes one finished more than a week ago" do
      old = job(status: :completed, finished_ago: 8.days)

      described_class.new.perform

      expect(Job.exists?(old.id)).to be(false)
    end

    it "keeps one finished inside the week" do
      recent = job(status: :completed, finished_ago: 6.days)

      described_class.new.perform

      expect(Job.exists?(recent.id)).to be(true)
    end

    it "removes a failed one too — a week is long enough to read an error" do
      failed = job(status: :failed, finished_ago: 8.days)

      described_class.new.perform

      expect(Job.exists?(failed.id)).to be(false)
    end

    # #cancel removes the upload but leaves the row, so these were the one class
    # of submission that accumulated forever.
    it "removes a cancelled one" do
      cancelled = job(status: :cancelled, finished_ago: 8.days)

      described_class.new.perform

      expect(Job.exists?(cancelled.id)).to be(false)
    end

    it "keeps the configured shared example result" do
      published = job(
        status: :completed,
        finished_ago: 90.days,
        job_id: ExampleResult.job_id_for("vcf")
      )

      described_class.new.perform

      expect(Job.exists?(published.id)).to be(true)
    end

    # What unchanged sample submissions open (SampleReplay). The replays that
    # opened it are ordinary submissions and go on the usual timer.
    it "keeps a sample's stored run, and removes an old replay of it" do
      stored = job(status: :completed, finished_ago: 90.days, input_sample: "human_vcf", sample_stored: true)
      replay = job(status: :completed, finished_ago: 8.days, input_sample: "human_vcf", replay_of: stored)

      described_class.new.perform

      expect(Job.exists?(stored.id)).to be(true)
      expect(Job.exists?(replay.id)).to be(false)
    end
  end

  describe "signed-in submissions" do
    it "survives the week that removes an anonymous one" do
      theirs = job(status: :completed, finished_ago: 8.days, user: user)
      anonymous = job(status: :completed, finished_ago: 8.days)

      described_class.new.perform

      expect(Job.exists?(theirs.id)).to be(true)
      expect(Job.exists?(anonymous.id)).to be(false)
    end

    it "is still swept on the longer window rather than kept forever" do
      ancient = job(status: :completed, finished_ago: 31.days, user: user)

      described_class.new.perform

      expect(Job.exists?(ancient.id)).to be(false)
    end
  end

  # The clock starts when the work finishes, not when it was submitted. A run
  # that takes three weeks must not be deleted out from under itself.
  describe "unfinished work" do
    it "is never in scope however old" do
      %i[pending queued running].each do |status|
        Job.create!(job_type: :vcf_file, status: status, created_at: 90.days.ago)
      end

      expect { described_class.new.perform }.not_to change(Job, :count)
    end

    # The case the status check exists for, and the only one that finds it: a job
    # that failed, was re-run, and is running again on a completed_at the retry
    # did not clear. Filtering on the date alone would delete it mid-run.
    it "spares a running job carrying a stale completion time" do
      revived = Job.create!(job_type: :vcf_file, status: :running, completed_at: 30.days.ago)

      described_class.new.perform

      expect(Job.exists?(revived.id)).to be(true)
    end

    it "ignores a finished job that never recorded when it finished" do
      undated = Job.create!(job_type: :vcf_file, status: :completed,
                            created_at: 90.days.ago, completed_at: nil)

      described_class.new.perform

      expect(Job.exists?(undated.id)).to be(true)
    end
  end

  describe "what goes with the job" do
    it "removes the upload directory before dropping the row" do
      old = job(status: :completed, finished_ago: 8.days)
      expect(JobArtifacts).to receive(:remove!).with(having_attributes(id: old.id))

      described_class.new.perform
    end

    # The database cascades these. Asserted because a missing ON DELETE CASCADE
    # would either raise on the delete or leave rows pointing at nothing.
    it "takes the analysis run and everything under it" do
      old = job(status: :completed, finished_ago: 8.days)
      run = AnalysisRun.create!(job: old, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                                annotation_provider: AnalysisRun::PROVIDER_NATIVE,
                                study_design: AnalysisRun::SINGLETON)
      allele = Allele.create!(
        assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
        chromosome_accession: "NC_000001.11", chrom_label: "chr1", pos: 100,
        end_pos: 100, ref: "A", alt: "G", variant_class: Allele::SNV,
        allele_hash: Allele.canonical_hash(
          assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
          chromosome_accession: "NC_000001.11", pos: 100, ref: "A", alt: "G"
        )
      )
      RunVariant.create!(analysis_run: run, allele: allele)
      AlleleAnnotationWriter.new(run).merge!(allele.id => { "gene_symbol" => "SCN2A" })

      described_class.new.perform

      expect(AnalysisRun.exists?(run.id)).to be(false)
      expect(RunVariant.where(analysis_run_id: run.id)).to be_empty
      expect(AlleleAnnotation.where(analysis_run_id: run.id)).to be_empty
      # Alleles are global and shared between runs. Reaping one submission must
      # never remove a variant another run still points at.
      expect(Allele.exists?(allele.id)).to be(true)
    end
  end

  describe "when a window is disabled" do
    it "keeps everything in that class" do
      allow(JobRetention).to receive(:anonymous_window).and_return(nil)
      old = job(status: :completed, finished_ago: 400.days)

      described_class.new.perform

      expect(Job.exists?(old.id)).to be(true)
    end
  end

  describe "a FASTA submission whose Helixer prediction still runs" do
    it "keeps it, upload and all, until the prediction ends" do
      old = job(status: :completed, finished_ago: 8.days, job_type: :file)
      prediction = HelixerPrediction.create!(job: old, state: "running", lineage: "vertebrate")

      described_class.new.perform
      expect(Job.exists?(old.id)).to be(true)
      expect(JobArtifacts).not_to have_received(:remove!)

      prediction.update!(state: "completed")
      described_class.new.perform
      expect(Job.exists?(old.id)).to be(false)
      expect(HelixerPrediction.exists?(prediction.id)).to be(false)
    end
  end
end
