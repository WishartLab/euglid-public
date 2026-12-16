require "rails_helper"

RSpec.describe ReferenceComparisonJob do
  around do |example|
    Dir.mktmpdir do |tmp|
      @tmp = tmp
      example.run
    end
  end

  let(:job) do
    record = Job.create!(
      job_type: :file,
      status: :running,
      result_accession: "GCF_000146045.2",
      comparison_status: "pending"
    )
    dir = File.join(@tmp, "uploads", record.job_id)
    path = File.join(dir, "genome.fasta")
    FileUtils.mkdir_p(dir)
    File.write(path, ">c1\nACGT\n")
    record.update!(genome_file_path: path)
    record
  end
  before do
    fasta = File.join(@tmp, "reference.fa")
    File.write(fasta, ">c1\nACGT\n")
    genome = Genome.create!(accession_number: "GCF_000146045.2", status: "complete", reference_fasta_path: fasta)
    genome.genes.create!(name: "Test", chromosome_accession: "c1", start: 1, stop: 4, orientation: "plus")
    allow(BioServiceClient).to receive(:comparison_state).and_return("job_id" => job.job_id, "state" => "unknown")
    allow(ReferenceComparisonPollJob).to receive(:perform_in)
  end

  let(:upload_path) { job.genome_file_path }
  let(:upload_dir) { File.dirname(upload_path) }

  it "does not compare a job cancelled before its comparison started" do
    job.update!(status: :cancelled)
    expect(BioServiceClient).not_to receive(:queue_comparison)

    described_class.new.perform(job.job_id)

    expect(job.reload.status).to eq("cancelled")
  end

  it "does not queue the comparison of a job cancelled while the reference was exported" do
    allow(SubmissionReference).to receive(:prepare!).and_wrap_original do |original, *args|
      original.call(*args).tap { Job.find_by(job_id: job.job_id).update!(status: :cancelled) }
    end
    expect(BioServiceClient).not_to receive(:queue_comparison)
    expect(ReferenceComparisonPollJob).not_to receive(:perform_in)

    described_class.new.perform(job.job_id)

    expect(job.reload.status).to eq("cancelled")
  end

  it "exports the reference, queues the comparison on the pipeline host and checks on it" do
    expect(BioServiceClient).to receive(:queue_comparison).with(
      hash_including(
        target_accession: "GCF_000146045.2",
        reference_fasta_path: File.join(@tmp, "reference.fa"),
        reference_genes_path: File.join(upload_dir, "reference_genes.jsonl"),
        reference_provenance: hash_including(assembly_accession: "GCF_000146045.2", annotation_release: nil),
        query_fasta_path: upload_path,
        query_label: "user_#{job.job_id}",
        job_id: job.job_id,
        out_dir: upload_dir,
        pipeline_parameters: { preset: "asm10" },
        attempt: 1
      )
    ).and_return("job_id" => job.job_id, "state" => "queued", "attempt" => 1, "ahead" => 1)
    expect(ReferenceComparisonPollJob).to receive(:perform_in).with(30.seconds, job.job_id, 1)

    described_class.new.perform(job.job_id)

    job.reload
    expect(job.status).to eq("running")
    expect(job.comparison_status).to eq("running")
    expect(job.current_step).to eq("Waiting for 1 other comparison to finish")
    # the host reads the export while the comparison runs; the poll removes it
    exported = JSON.parse(File.read(File.join(upload_dir, "reference_genes.jsonl")))
    expect(exported).to include("contig" => "c1", "start" => 1, "stop" => 4, "strand" => 1)
  end

  it "queues the attempt it is given" do
    expect(BioServiceClient).to receive(:queue_comparison).with(hash_including(attempt: 2))
      .and_return("state" => "queued", "attempt" => 2, "ahead" => 0)
    expect(ReferenceComparisonPollJob).to receive(:perform_in).with(30.seconds, job.job_id, 2)

    described_class.new.perform(job.job_id, 2)
    expect(job.reload.current_step).to eq("Waiting for the comparison to start")
  end

  # A deploy can restart this job after it queued the comparison; the export
  # must not be replaced under a comparison reading it.
  it "only goes back to checking on an attempt already on the host" do
    allow(BioServiceClient).to receive(:comparison_state)
      .and_return("job_id" => job.job_id, "state" => "running", "attempt" => 1)
    expect(SubmissionReference).not_to receive(:prepare!)
    expect(BioServiceClient).not_to receive(:queue_comparison)
    expect(ReferenceComparisonPollJob).to receive(:perform_in).with(30.seconds, job.job_id, 1)

    described_class.new.perform(job.job_id)
  end

  it "tries again later, without failing, while the pipeline host cannot be reached" do
    allow(BioServiceClient).to receive(:queue_comparison)
      .and_raise(BioServiceClient::Unavailable.new("Bio service unavailable: connection refused"))
    expect(described_class).to receive(:perform_in).with(60.seconds, job.job_id, 1)
    expect(ReferenceComparisonPollJob).not_to receive(:perform_in)

    expect { described_class.new.perform(job.job_id) }.not_to raise_error
    expect(job.reload.status).to eq("running")
    expect(job.error_detail).to be_nil
  end

  it "runs on its own queue, apart from the interactive pool" do
    expect(described_class.get_sidekiq_options["queue"].to_s).to eq("fasta_comparison")
  end

  it "uses asm20 for the weak reference explicitly selected by the user" do
    job.update!(match_candidates: [ { "accession" => job.result_accession, "score" => 0.003,
                                      "above_threshold" => false } ])
    expect(BioServiceClient).to receive(:queue_comparison)
      .with(hash_including(pipeline_parameters: { preset: "asm20" })).and_return("state" => "queued")

    described_class.new.perform(job.job_id)
  end

  # minimap2's asm presets are divergence bands; the chosen candidate's ANI
  # estimate places the pair in one. Bonobo vs chimpanzee (~99.6%) gets the
  # strict preset, bonobo vs human (~98.7%) the default, and a pair too
  # distant for sourmash to estimate (an explicit nil) the permissive one
  # even though the containment score alone looked acceptable.
  {
    0.996 => "asm5",
    0.987 => "asm10",
    0.93 => "asm20",
    nil => "asm20"
  }.each do |ani, preset|
    it "chooses #{preset} for an estimated ANI of #{ani.inspect}" do
      job.update!(match_candidates: [ { "accession" => job.result_accession, "score" => 0.9,
                                        "above_threshold" => true, "estimated_ani" => ani } ])
      expect(BioServiceClient).to receive(:queue_comparison)
        .with(hash_including(pipeline_parameters: { preset: preset })).and_return("state" => "queued")

      described_class.new.perform(job.job_id)
    end
  end

  # Not failed yet: Sidekiq retries, and SubmissionFailure fails the job and its
  # comparison once no attempt is left.
  it "keeps the diagnostic for admins and re-raises when the host refuses the comparison" do
    allow(BioServiceClient).to receive(:queue_comparison).and_raise(BioServiceClient::Error.new("HTTP 400: bad"))

    expect { described_class.new.perform(job.job_id) }.to raise_error(BioServiceClient::Error)
    job.reload
    expect(job.status).to eq("running")
    expect(job.comparison_status).to eq("running")
    expect(job.error_detail).to eq("BioServiceClient::Error: HTTP 400: bad")
    expect(job.error_message).to be_nil
  end

  it "stops before calling the bioservice when the reference FASTA is missing" do
    File.delete(File.join(@tmp, "reference.fa"))
    expect(BioServiceClient).not_to receive(:queue_comparison)
    expect { described_class.new.perform(job.job_id) }.to raise_error(/no readable local FASTA/)
    expect(job.reload.error_detail).to include("no readable local FASTA")
  end

  context "when the job is not a reference match" do
    let(:job) { Job.create!(job_type: :file, status: :running) }

    it "skips without calling the bioservice" do
      expect(BioServiceClient).not_to receive(:queue_comparison)
      described_class.new.perform(job.job_id)
      expect(job.reload.comparison_status).to eq("none")
    end
  end

  it "does not re-run against an already-reclaimed upload" do
    job.update!(upload_purged_at: Time.current)
    expect(BioServiceClient).not_to receive(:queue_comparison)

    described_class.new.perform(job.job_id)
  end
end
