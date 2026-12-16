require "rails_helper"

# HelixerPredictionJob, HelixerPollJob and HelixerCancelJob: a prediction
# queued on the Helixer service, followed to its end, added to the results once the
# comparison has published them, and never allowed to change or fail them.
RSpec.describe "Helixer jobs" do
  around do |example|
    saved = ENV["HELIXER_SERVICE_URL"]
    ENV["HELIXER_SERVICE_URL"] = "http://192.168.66.3:8000"
    Dir.mktmpdir do |tmp|
      @tmp = tmp
      example.run
    ensure
      ENV["HELIXER_SERVICE_URL"] = saved
    end
  end

  let(:job) do
    record = Job.create!(job_type: :file, status: :running, result_accession: "GCF_000146045.2",
                         comparison_status: "running", current_step: "Running minimap2")
    dir = File.join(@tmp, "uploads", record.job_id)
    FileUtils.mkdir_p(dir)
    File.write(File.join(dir, "genome.fasta"), ">c1\nACGT\n")
    record.update!(genome_file_path: File.join(dir, "genome.fasta"))
    record
  end
  let(:dir) { File.dirname(job.genome_file_path) }
  let!(:prediction) { HelixerPrediction.create!(job: job, state: "running", lineage: "fungi", step: "Waiting to start") }
  let(:merge_answer) { JSON.parse(File.read(Rails.root.join("spec/fixtures/helixer_seam/merge_response.json"))) }

  def host(state, attempt: 1, **extra)
    allow(BioServiceClient).to receive(:helixer_state).with(job.job_id)
      .and_return({ "job_id" => job.job_id, "state" => state, "attempt" => attempt }.merge(extra.deep_stringify_keys))
  end

  def complete_comparison!
    job.update!(status: :completed, comparison_status: "completed", completed_at: Time.current)
  end

  def write_helixer_artifacts
    HelixerPrediction::ARTIFACTS.each { |name| File.write(File.join(dir, name), "{}") }
  end

  describe HelixerPredictionJob do
    it "queues the prediction on the Helixer service with its lineage model, then checks on it" do
      host("unknown")
      expect(BioServiceClient).to receive(:queue_helixer)
        .with(job_id: job.job_id, attempt: 1, lineage: "fungi", upload_fasta_path: job.genome_file_path, out_dir: dir)
        .and_return({ "state" => "queued", "attempt" => 1, "ahead" => 2 })
      expect(HelixerPollJob).to receive(:perform_in).with(60.seconds, job.job_id, 1)

      described_class.new.perform(job.job_id)

      expect(prediction.reload).to have_attributes(step: "Waiting for 2 other predictions on the GPU", queue_ahead: 2)
    end

    it "only goes back to checking on an attempt already on the host (a restart, a duplicate)" do
      host("running")
      expect(BioServiceClient).not_to receive(:queue_helixer)
      expect(HelixerPollJob).to receive(:perform_in).with(60.seconds, job.job_id, 1)
      described_class.new.perform(job.job_id)
    end

    it "records the host's reason when it lacks the build or the model" do
      host("unknown")
      allow(BioServiceClient).to receive(:queue_helixer)
        .and_return({ "state" => "unavailable", "reason" => "The fungi model is missing on the Helixer host" })
      described_class.new.perform(job.job_id)
      expect(prediction.reload).to have_attributes(state: "unavailable",
                                                   reason: "The fungi model is missing on the Helixer host")
    end

    it "asks again while the Helixer service cannot be reached, then gives up with the reason" do
      allow(BioServiceClient).to receive(:helixer_state).and_raise(BioServiceClient::Unavailable.new("refused"))
      expect(described_class).to receive(:perform_in).with(5.minutes, job.job_id, 1)
      described_class.new.perform(job.job_id)
      expect(prediction.reload.state).to eq("running")

      prediction.update!(unreachable_since: 3.days.ago)
      described_class.new.perform(job.job_id)
      expect(prediction.reload).to have_attributes(state: "failed", reason: "The Helixer service could not be reached")
      expect(job.reload.status).to eq("running") # the comparison goes on
    end

    it "records Helixer as unavailable when the Helixer service is no longer configured" do
      ENV["HELIXER_SERVICE_URL"] = nil
      described_class.new.perform(job.job_id)
      expect(prediction.reload.state).to eq("unavailable")
    end

    it "does nothing for a prediction already ended or a cancelled job" do
      prediction.update!(state: "completed")
      expect(BioServiceClient).not_to receive(:helixer_state)
      described_class.new.perform(job.job_id)
      prediction.update!(state: "running")
      job.update!(status: :cancelled)
      described_class.new.perform(job.job_id)
    end

    it "fails the prediction, not the job, when the upload is already gone" do
      job.update!(upload_purged_at: Time.current)
      described_class.new.perform(job.job_id)
      expect(prediction.reload).to have_attributes(state: "failed",
                                                   reason: "The upload was removed before Helixer could read it")
    end
  end

  describe HelixerPollJob do
    it "follows the prediction while it waits and while it runs" do
      host("queued", ahead: 0)
      expect(HelixerPollJob).to receive(:perform_in).with(60.seconds, job.job_id, 1).twice
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload.step).to eq("Waiting for the GPU")

      host("running", worker_alive: true)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload).to have_attributes(step: "Predicting genes on the GPU", queue_ahead: nil)
      expect(prediction.running_since).to be_present
    end

    it "shows where the run is on Hugging Face, as the service reports it" do
      host("running", worker_alive: true, step: "Waiting for a GPU on Hugging Face (a10g-large)")
      allow(HelixerPollJob).to receive(:perform_in)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload.step).to eq("Waiting for a GPU on Hugging Face (a10g-large)")
      started = prediction.running_since

      host("running", worker_alive: true, step: "Predicting genes on Hugging Face (A10G 24 GB)")
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload).to have_attributes(step: "Predicting genes on Hugging Face (A10G 24 GB)",
                                                   running_since: started)
    end

    it "stops and fails a run past its limit" do
      host("running", worker_alive: true)
      prediction.update!(running_since: 3.days.ago)
      expect(BioServiceClient).to receive(:cancel_helixer).with(job.job_id)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload).to have_attributes(state: "failed", reason: "Helixer ran for more than 48 hours and was stopped")
    end

    it "waits for the comparison's results when Helixer finishes first, then adds the predictions" do
      host("completed", result: { gff3: "helixer.gff3" })
      allow(BioServiceClient).to receive(:merge_helixer).and_return(merge_answer)
      expect(HelixerPollJob).to receive(:perform_in).with(60.seconds, job.job_id, 1)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(BioServiceClient).not_to have_received(:merge_helixer)
      expect(prediction.reload).to have_attributes(state: "running", step: "Waiting for the comparison's results")

      complete_comparison!
      write_helixer_artifacts
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(BioServiceClient).to have_received(:merge_helixer)
        .with(job_id: job.job_id, upload_dir: dir, upload_fasta_path: job.genome_file_path).once

      expect(prediction.reload).to have_attributes(state: "completed", step: nil)
      expect(prediction.summary["added"]).to eq(10)
      expect(prediction.run.dig("build", "version")).to eq("Helixer.py 0.3.7")
      expect(prediction.run_summary).to include(gpu: "NVIDIA A10G", flavor: "a10g-large")
    end

    it "reclaims the upload when Helixer ends after the comparison has let go of it" do
      complete_comparison!
      HelixerPrediction.comparison_released!(job)
      write_helixer_artifacts
      host("completed")
      allow(BioServiceClient).to receive(:merge_helixer).and_return(merge_answer)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(job.reload.upload_purged_at).to be_present
      expect(File.exist?(job.genome_file_path)).to be(false)
      expect(File.exist?(File.join(dir, "helixer.json"))).to be(true)
    end

    it "keeps the upload while the comparison still reads it (completeness running)" do
      complete_comparison!
      write_helixer_artifacts
      host("completed")
      allow(BioServiceClient).to receive(:merge_helixer).and_return(merge_answer)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload.state).to eq("completed")
      expect(File.exist?(job.genome_file_path)).to be(true)
    end

    it "adds nothing twice: a duplicate check after the end changes nothing" do
      complete_comparison!
      write_helixer_artifacts
      host("completed")
      expect(BioServiceClient).to receive(:merge_helixer).once.and_return(merge_answer)
      2.times { HelixerPollJob.new.perform(job.job_id, 1) }
      expect(prediction.reload.state).to eq("completed")
    end

    it "fails the prediction, never the result, when Helixer's output cannot be read" do
      complete_comparison!
      host("completed")
      allow(BioServiceClient).to receive(:merge_helixer).and_return(
        { "success" => false, "error_kind" => "malformed_output", "error" => "Helixer's GFF3 could not be read: line 3" })
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload).to have_attributes(state: "failed",
                                                   reason: "Helixer's output could not be read as gene models")
      expect(prediction.error_detail).to include("line 3")
      expect(job.reload).to have_attributes(status: "completed", comparison_status: "completed")
    end

    it "fails a prediction whose merge reports success without its files" do
      complete_comparison!
      host("completed")
      allow(BioServiceClient).to receive(:merge_helixer).and_return(merge_answer)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload).to have_attributes(state: "failed", reason: "Helixer's predictions could not be saved")
    end

    it "checks again later when the pipeline host cannot add the predictions yet" do
      complete_comparison!
      host("completed")
      allow(BioServiceClient).to receive(:merge_helixer).and_raise(BioServiceClient::TimedOut.new("timed out"))
      expect(HelixerPollJob).to receive(:perform_in).with(60.seconds, job.job_id, 1)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload.state).to eq("running")
    end

    it "does not merge twice while another check is already adding the predictions" do
      complete_comparison!
      host("completed")
      prediction.update!(step: HelixerPollJob::MERGING)
      expect(BioServiceClient).not_to receive(:merge_helixer)
      expect(HelixerPollJob).to receive(:perform_in).with(60.seconds, job.job_id, 1)
      HelixerPollJob.new.perform(job.job_id, 1)
    end

    it "fails the prediction when the pipeline host refuses to add it" do
      complete_comparison!
      host("completed")
      allow(BioServiceClient).to receive(:merge_helixer).and_raise(BioServiceClient::Error.new("HTTP 422: bad"))
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload).to have_attributes(state: "failed", reason: "Helixer's predictions could not be added to the results")
    end

    it "frees the GPU when the comparison failed while Helixer still waits or runs" do
      job.update!(status: :failed, comparison_status: "failed")
      host("running", worker_alive: true)
      expect(BioServiceClient).to receive(:cancel_helixer).with(job.job_id)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload.state).to eq("failed")
    end

    it "ends the prediction when the comparison failed" do
      job.update!(status: :failed, comparison_status: "failed")
      host("completed")
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload.reason).to include("comparison did not complete")
    end

    it "runs a failed first attempt again, then fails with a reason the submitter can read" do
      host("failed", error: { status: 500, type: "RuntimeError", detail: "No GPU is visible on the Helixer host" })
      expect(HelixerPredictionJob).to receive(:perform_async).with(job.job_id, 2)
      HelixerPollJob.new.perform(job.job_id, 1)
      expect(prediction.reload).to have_attributes(state: "running", step: "Running Helixer again")

      host("failed", attempt: 2, error: { status: 500, type: "RuntimeError", detail: "No GPU is visible on the Helixer host" })
      HelixerPollJob.new.perform(job.job_id, 2)
      expect(prediction.reload).to have_attributes(state: "failed", reason: "No GPU was available on the Helixer host")
      expect(prediction.error_detail).to include("No GPU is visible")
      expect(job.reload.status).to eq("running")
    end

    it "stops a check for an attempt the host no longer holds" do
      host("queued", attempt: 2)
      expect(HelixerPollJob).not_to receive(:perform_in)
      HelixerPollJob.new.perform(job.job_id, 1)
    end

    it "queues the attempt again when the host has forgotten it" do
      host("unknown")
      expect(HelixerPredictionJob).to receive(:perform_async).with(job.job_id, 1)
      HelixerPollJob.new.perform(job.job_id, 1)
    end
  end

  describe HelixerCancelJob do
    before { job.update!(status: :cancelled) }

    it "keeps the files while the Helixer service stops the prediction, then removes them" do
      HelixerPrediction.comparison_released!(job)
      allow(BioServiceClient).to receive(:cancel_helixer).and_return({ "state" => "running", "cancel_requested" => true })
      expect(HelixerCancelJob).to receive(:perform_in).with(10.seconds, job.job_id)
      HelixerCancelJob.new.perform(job.job_id)
      expect(Dir.exist?(dir)).to be(true)

      allow(BioServiceClient).to receive(:cancel_helixer).and_return({ "state" => "cancelled" })
      HelixerCancelJob.new.perform(job.job_id)
      expect(prediction.reload).to have_attributes(state: "cancelled", reason: "The submission was cancelled")
      expect(Dir.exist?(dir)).to be(false)
    end

    it "leaves the files to the comparison's cancel while it is still stopping" do
      allow(BioServiceClient).to receive(:cancel_helixer).and_return({ "state" => "cancelled" })
      HelixerCancelJob.new.perform(job.job_id)
      expect(prediction.reload.state).to eq("cancelled")
      expect(Dir.exist?(dir)).to be(true)
    end
  end
end
