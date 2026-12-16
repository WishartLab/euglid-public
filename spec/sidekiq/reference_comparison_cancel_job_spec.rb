require "rails_helper"

RSpec.describe ReferenceComparisonCancelJob do
  around do |example|
    Dir.mktmpdir do |tmp|
      @tmp = tmp
      example.run
    end
  end

  let(:job) do
    record = Job.create!(job_type: :file, status: :cancelled, result_accession: "GCF_000146045.2",
                         comparison_status: "running")
    dir = File.join(@tmp, "uploads", record.job_id)
    FileUtils.mkdir_p(dir)
    File.write(File.join(dir, "genome.fasta"), ">c1\nACGT\n")
    record.update!(genome_file_path: File.join(dir, "genome.fasta"))
    record
  end
  let(:upload_dir) { File.dirname(job.genome_file_path) }

  def host(state, **extra)
    allow(BioServiceClient).to receive(:cancel_comparison).with(job.job_id)
      .and_return({ "job_id" => job.job_id, "state" => state }.merge(extra).deep_stringify_keys)
  end

  it "keeps the files while the host is still stopping the comparison" do
    host("running", cancel_requested: true)
    expect(described_class).to receive(:perform_in).with(10.seconds, job.job_id)

    described_class.new.perform(job.job_id)

    expect(Dir.exist?(upload_dir)).to be(true)
  end

  %w[cancelled completed failed unknown].each do |state|
    it "removes the files once the comparison is #{state} on the host" do
      host(state)
      expect(described_class).not_to receive(:perform_in)

      described_class.new.perform(job.job_id)

      expect(Dir.exist?(upload_dir)).to be(false)
    end
  end

  it "asks again, however long, while the pipeline host cannot be reached" do
    allow(BioServiceClient).to receive(:cancel_comparison).and_raise(BioServiceClient::Unavailable, "timed out")
    expect(described_class).to receive(:perform_in).with(60.seconds, job.job_id)

    expect { described_class.new.perform(job.job_id) }.not_to raise_error
    expect(Dir.exist?(upload_dir)).to be(true)
  end

  it "leaves a job that is not cancelled alone" do
    job.update!(status: :running)
    expect(BioServiceClient).not_to receive(:cancel_comparison)

    described_class.new.perform(job.job_id)

    expect(Dir.exist?(upload_dir)).to be(true)
  end

  it "leaves the files to HelixerCancelJob while Helixer still runs on the Helixer service" do
    prediction = HelixerPrediction.create!(job: job, state: "running", lineage: "fungi")
    host("cancelled")

    described_class.new.perform(job.job_id)

    expect(Dir.exist?(upload_dir)).to be(true)
    expect(prediction.reload.comparison_released_at).to be_present
  end
end
