require "rails_helper"

RSpec.describe ReferenceComparisonPollJob do
  around do |example|
    Dir.mktmpdir do |tmp|
      @tmp = tmp
      example.run
    end
  end

  let(:job) do
    record = Job.create!(job_type: :file, status: :running, result_accession: "GCF_000146045.2",
                         comparison_status: "running", current_step: "Running minimap2")
    dir = File.join(@tmp, "uploads", record.job_id)
    FileUtils.mkdir_p(dir)
    File.write(File.join(dir, "genome.fasta"), ">c1\nACGT\n")
    File.write(File.join(dir, "reference_genes.jsonl"), "{}\n")
    record.update!(genome_file_path: File.join(dir, "genome.fasta"))
    record
  end
  let(:upload_path) { job.genome_file_path }
  let(:upload_dir) { File.dirname(upload_path) }

  def host(state, **extra)
    allow(BioServiceClient).to receive(:comparison_state).with(job.job_id)
      .and_return({ "job_id" => job.job_id, "state" => state, "attempt" => 1 }.merge(extra).deep_stringify_keys)
  end

  def write_comparison_artifacts
    File.write(File.join(upload_dir, "comparison.json"), '{"format":"cgview-comparative-v1"}')
    File.write(File.join(upload_dir, "genes.json"), '{"format":"submission-genes-v1","genes":[]}')
    File.write(File.join(upload_dir, "comparison.metadata.json"), '{"alignment_count":12}')
  end

  it "checks again while the comparison waits, saying it waits" do
    host("queued", ahead: 2)
    expect(described_class).to receive(:perform_in).with(30.seconds, job.job_id, 1)
    described_class.new.perform(job.job_id, 1)
    expect(job.reload.current_step).to eq("Waiting for 2 other comparisons to finish")
    expect(job.comparison_queue_ahead).to eq(2)
    expect(SubmissionQueue.ahead(job)).to eq(2)
  end

  it "follows the comparison's place in the queue as the ones ahead finish" do
    host("queued", ahead: 2)
    allow(described_class).to receive(:perform_in)
    described_class.new.perform(job.job_id, 1)
    host("queued", ahead: 0)
    described_class.new.perform(job.job_id, 1)
    expect(job.reload.comparison_queue_ahead).to eq(0)
    expect(job.current_step).to eq("Waiting for the comparison to start")
  end

  it "checks again while it runs, leaving the host's own step in place" do
    host("running", worker_alive: true)
    expect(described_class).to receive(:perform_in).with(30.seconds, job.job_id, 1)
    described_class.new.perform(job.job_id, 1)
    expect(job.reload.current_step).to eq("Running minimap2")
  end

  it "takes a comparison out of the queue once it runs" do
    job.update!(comparison_queue_ahead: 1)
    host("running", worker_alive: true)
    allow(described_class).to receive(:perform_in)
    described_class.new.perform(job.job_id, 1)
    expect(job.reload.comparison_queue_ahead).to be_nil
    expect(SubmissionQueue.ahead(job)).to be_nil
  end

  it "checks again, however long, while the pipeline host cannot be reached" do
    allow(BioServiceClient).to receive(:comparison_state).and_raise(BioServiceClient::TimedOut.new("timed out"))
    expect(described_class).to receive(:perform_in).with(30.seconds, job.job_id, 1)
    expect { described_class.new.perform(job.job_id, 1) }.not_to raise_error
    expect(job.reload.status).to eq("running")
  end

  it "completes the job once the artifacts exist, and reclaims the upload and the export" do
    write_comparison_artifacts
    File.write("#{upload_path}.sig", "{}")
    host("completed", result: { cache_key: "user_x", alignment_count: 12 })
    expect(described_class).not_to receive(:perform_in)

    described_class.new.perform(job.job_id, 1)

    job.reload
    expect(job.status).to eq("completed")
    expect(job.comparison_status).to eq("completed")
    expect(job.progress).to eq(100)
    expect(job.current_step).to eq("Comparison complete")
    expect(job.upload_purged_at).to be_present
    expect(File.exist?(upload_path)).to be(false)
    expect(File.exist?("#{upload_path}.sig")).to be(false)
    expect(File.exist?(File.join(upload_dir, "comparison.json"))).to be(true)
    expect(File.exist?(File.join(upload_dir, "reference_genes.jsonl"))).to be(false)
  end

  it "completes the job when the results are out, keeping what completeness still reads" do
    write_comparison_artifacts
    host("running", worker_alive: true, results: { cache_key: "user_x", alignment_count: 12 })
    expect(described_class).to receive(:perform_in).with(30.seconds, job.job_id, 1, true)

    described_class.new.perform(job.job_id, 1)

    job.reload
    expect(job.status).to eq("completed")
    expect(job.comparison_status).to eq("completed")
    expect(job.current_step).to eq("Comparison complete")
    expect(job.upload_purged_at).to be_nil
    expect(File.exist?(upload_path)).to be(true)
    expect(File.exist?(File.join(upload_dir, "reference_genes.jsonl"))).to be(true)
  end

  it "fails the attempt when the results are out without their artifacts" do
    host("running", worker_alive: true, results: { cache_key: "user_x" })
    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id, 2)
    expect(described_class).not_to receive(:perform_in)

    described_class.new.perform(job.job_id, 1)
    expect(job.reload.status).to eq("running")
  end

  describe "after the results" do
    before do
      write_comparison_artifacts
      job.update!(status: :completed, comparison_status: "completed")
    end

    it "checks again while completeness runs, or the host cannot be reached" do
      host("running", worker_alive: true, results: { cache_key: "user_x" })
      expect(described_class).to receive(:perform_in).with(30.seconds, job.job_id, 1, true).twice

      described_class.new.perform(job.job_id, 1, true)
      allow(BioServiceClient).to receive(:comparison_state).and_raise(BioServiceClient::TimedOut.new("timed out"))
      described_class.new.perform(job.job_id, 1, true)

      expect(File.exist?(upload_path)).to be(true)
      expect(job.reload.status).to eq("completed")
    end

    it "reclaims the upload and the export once the host is done" do
      host("completed", result: { cache_key: "user_x", alignment_count: 12 })
      expect(described_class).not_to receive(:perform_in)

      described_class.new.perform(job.job_id, 1, true)

      job.reload
      expect(job.status).to eq("completed")
      expect(job.upload_purged_at).to be_present
      expect(File.exist?(upload_path)).to be(false)
      expect(File.exist?(File.join(upload_dir, "reference_genes.jsonl"))).to be(false)
    end

    it "keeps the results however the host's run ends" do
      host("failed", error: { status: 500, type: "Interrupted", detail: "interrupted 3 times" })
      expect(ReferenceComparisonJob).not_to receive(:perform_async)

      described_class.new.perform(job.job_id, 1, true)

      job.reload
      expect(job.status).to eq("completed")
      expect(job.comparison_status).to eq("completed")
      expect(File.exist?(upload_path)).to be(false)
    end

    it "stops for a job that is no longer complete" do
      job.update!(status: :failed)
      expect(BioServiceClient).not_to receive(:comparison_state)
      described_class.new.perform(job.job_id, 1, true)
    end
  end

  it "runs the comparison again when the first attempt failed on the host" do
    host("failed", error: { status: 500, type: "RuntimeError", detail: "minimap2 failed (rc=-9)" })
    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id, 2)

    described_class.new.perform(job.job_id, 1)

    job.reload
    expect(job.status).to eq("running")
    expect(job.error_detail).to eq("BioServiceClient::Error: HTTP 500: minimap2 failed (rc=-9)")
    expect(File.exist?(upload_path)).to be(true)
  end

  it "fails the job at once with the host's words when the host refused the upload" do
    refusal = "No assembly alignments found between your genome and the selected reference: minimap2 aligned " \
              "none of its sequence, so no genes could be transferred."
    host("failed", error: { status: 422, type: "UploadRefused", detail: refusal })
    expect(ReferenceComparisonJob).not_to receive(:perform_async)

    described_class.new.perform(job.job_id, 1)

    job.reload
    expect(job.status).to eq("failed")
    expect(job.comparison_status).to eq("failed")
    expect(job.error_message).to eq(refusal)
    expect(job.comparison_error).to eq(refusal)
    expect(job.error_detail).to start_with("BioServiceClient::Error: HTTP 422: ")
  end

  it "fails the job, naming the step, when the last attempt failed too" do
    allow(BioServiceClient).to receive(:comparison_state).and_return(
      "job_id" => job.job_id, "state" => "failed", "attempt" => 2,
      "error" => { "status" => 500, "type" => "RuntimeError", "detail" => "minimap2 failed (rc=-9)" })
    expect(ReferenceComparisonJob).not_to receive(:perform_async)

    described_class.new.perform(job.job_id, 2)

    job.reload
    expect(job.status).to eq("failed")
    expect(job.comparison_status).to eq("failed")
    expect(job.error_message).to eq(
      "We encountered an error in the “Running minimap2” step of the pipeline. It was retried once and failed again.")
    expect(job.error_detail).to eq("BioServiceClient::Error: HTTP 500: minimap2 failed (rc=-9)")
    expect(File.exist?(upload_path)).to be(true)  # kept, so it could be run again
  end

  it "treats a completed comparison without its artifacts as a failed attempt" do
    File.write(File.join(upload_dir, "comparison.json"), "{}")
    host("completed", result: {})
    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id, 2)

    described_class.new.perform(job.job_id, 1)
    expect(job.reload.status).to eq("running")
    expect(job.error_detail).to include("finished before its artifacts were written")
  end

  it "never queues a comparison cancelled on the host again" do
    host("cancelled")
    expect(ReferenceComparisonJob).not_to receive(:perform_async)
    expect(described_class).not_to receive(:perform_in)
    described_class.new.perform(job.job_id, 1)
  end

  it "queues the same attempt again when the host no longer knows it" do
    allow(BioServiceClient).to receive(:comparison_state).and_return("job_id" => job.job_id, "state" => "unknown")
    expect(ReferenceComparisonJob).to receive(:perform_async).with(job.job_id, 1)
    described_class.new.perform(job.job_id, 1)
  end

  it "stops when the host holds another attempt, or the job is no longer running" do
    allow(BioServiceClient).to receive(:comparison_state)
      .and_return("job_id" => job.job_id, "state" => "running", "attempt" => 2)
    expect(described_class).not_to receive(:perform_in)
    described_class.new.perform(job.job_id, 1)

    job.update!(status: :completed, comparison_status: "completed")
    expect(BioServiceClient).not_to receive(:comparison_state)
    described_class.new.perform(job.job_id, 2)
  end

  describe "the artifacts a completed comparison must have" do
    let(:v1_files) do
      %w[assembly.report.json alignment.paf transferred_genes.gff3 candidate_genes.tsv ambiguous_genes.tsv
         unsupported_genes.tsv]
    end

    def finished(format, files, stages: [])
      write_comparison_artifacts
      files.each { |name| File.write(File.join(upload_dir, name), "x\n") }
      File.write(File.join(upload_dir, "comparison.metadata.json"), { report_format: format }.to_json)
      File.write(File.join(upload_dir, "run.receipt.json"), { outcome: "completed", stages: stages }.to_json)
    end

    def complete?
      job.update!(status: :running, comparison_status: "running", error_detail: nil)
      described_class.new.send(:comparison_artifacts_present?, job)
    end

    it "requires each report format's own exports" do
      finished("assembly-report-v2", v1_files)
      expect(complete?).to be(false)
      finished("assembly-report-v3", v1_files + %w[unaligned_regions.tsv])
      expect(complete?).to be(false)
      finished("assembly-report-v3", v1_files + %w[unaligned_regions.tsv assembly_differences.bedpe])
      expect(complete?).to be(true)
      # v4 adds the upload's own map, which the results page opens on
      FileUtils.rm_f(File.join(upload_dir, "submission.cgview.json"))
      finished("assembly-report-v4", v1_files + %w[unaligned_regions.tsv assembly_differences.bedpe])
      expect(complete?).to be(false)
      finished("assembly-report-v4", v1_files + %w[unaligned_regions.tsv assembly_differences.bedpe
                                                   submission.cgview.json])
      expect(complete?).to be(true)
    end

    it "requires the completeness and contamination tables only when their stage completed" do
      files = v1_files + %w[unaligned_regions.tsv assembly_differences.bedpe]
      finished("assembly-report-v3", files, stages: [ { name: "completeness_assessment", outcome: "completed" } ])
      expect(complete?).to be(false)
      finished("assembly-report-v3", files, stages: [ { name: "completeness_assessment", outcome: "unavailable" },
                                                      { name: "contamination_screen", outcome: "unavailable" } ])
      expect(complete?).to be(true)
      finished("assembly-report-v3", files, stages: [ { name: "contamination_screen", outcome: "completed" } ])
      expect(complete?).to be(false)
    end

    it "requires genes.json" do
      finished("assembly-report-v4", v1_files + %w[unaligned_regions.tsv assembly_differences.bedpe
                                                   submission.cgview.json])
      File.delete(File.join(upload_dir, "genes.json"))
      expect(complete?).to be(false)
    end
  end

  describe "with Helixer reading the upload too" do
    it "keeps the uploaded FASTA while Helixer runs, and records that the comparison is done with it" do
      prediction = HelixerPrediction.create!(job: job, state: "running", lineage: "fungi")
      write_comparison_artifacts
      host("completed", result: { cache_key: "user_x", alignment_count: 12 })

      described_class.new.perform(job.job_id, 1)

      expect(job.reload.status).to eq("completed")
      expect(job.upload_purged_at).to be_nil
      expect(File.exist?(upload_path)).to be(true)
      expect(File.exist?(File.join(upload_dir, "reference_genes.jsonl"))).to be(false)
      expect(prediction.reload.comparison_released_at).to be_present
    end

    it "reclaims the upload as before once Helixer has ended" do
      HelixerPrediction.create!(job: job, state: "unavailable", lineage: nil, reason: "no model")
      write_comparison_artifacts
      host("completed", result: { cache_key: "user_x", alignment_count: 12 })

      described_class.new.perform(job.job_id, 1)

      expect(job.reload.upload_purged_at).to be_present
      expect(File.exist?(upload_path)).to be(false)
    end
  end
end
