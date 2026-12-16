require "rails_helper"

RSpec.describe SubmissionRunReceipt do
  let(:job) { Job.create!(job_id: "job_#{SecureRandom.hex(4)}", job_type: :file, status: :running) }
  let(:directory) { Rails.root.join("data", "uploads", job.job_id) }
  before do
    FileUtils.mkdir_p(directory)
    job.update!(genome_file_path: directory.join("genome.fasta").to_s)
  end
  after { FileUtils.rm_rf(directory) }

  it "separates confirmation, queue and computation and records failures" do
    described_class.event(job, "awaiting_confirmation")
    travel 120.seconds do
      described_class.event(job, "reference_selected")
      described_class.event(job, "comparison_enqueued")
    end
    travel 150.seconds do
      described_class.event(job, "comparison_started")
      expect { described_class.measure(job, "reference_annotation_export") { raise "missing reference" } }.to raise_error("missing reference")
    end
    receipt = JSON.parse(File.read(directory.join("orchestration.receipt.json")))
    expect(receipt.dig("waiting", "confirmation_seconds", "seconds")).to be_within(1).of(120)
    expect(receipt.dig("waiting", "comparison_queue_seconds", "seconds")).to be_within(1).of(30)
    expect(receipt.dig("waiting", "matching_queue_seconds", "measurement")).to eq("unavailable")
    expect(receipt.dig("stages", "reference_annotation_export", "outcome")).to eq("failed")
    expect(receipt.dig("stages", "reference_annotation_export", "wall_seconds")).to be < 5
  end

  it "never lets the receipt stop a submission" do
    path = directory.join("orchestration.receipt.json")
    File.write(path, "{truncated")
    expect { described_class.event(job, "reference_selected") }.not_to raise_error
    receipt = JSON.parse(File.read(path))
    expect(receipt["events"]).to have_key("reference_selected")
    expect(receipt["recovered_from_unreadable_receipt"]).to be(true)

    allow(File).to receive(:rename).and_raise(Errno::ENOSPC)
    expect { described_class.event(job, "comparison_enqueued") }.not_to raise_error
    expect(described_class.measure(job, "reference_annotation_export") { :exported }).to eq(:exported)
    expect(Dir.glob(directory.join("*.tmp"))).to be_empty
  end
end
