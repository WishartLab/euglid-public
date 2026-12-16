require "rails_helper"

RSpec.describe SampleReplay do
  # A human VCF sample: these exact bytes, as config/sample_inputs.yml would name them.
  let(:dir) { Pathname(Dir.mktmpdir) }
  let(:sample_bytes) { "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".b }
  let(:samples) do
    File.binwrite(dir.join("sample.vcf.gz"), sample_bytes)
    config = dir.join("samples.yml")
    File.write(config, { "human_vcf" => { "file" => "sample.vcf.gz", "bytes" => sample_bytes.bytesize,
                                          "sha256" => Digest::SHA256.hexdigest(sample_bytes),
                                          "title" => "CEPH trio, chromosome 20" } }.to_yaml)
    SampleInputs.new(config: config, directory: dir)
  end

  before { allow(SampleInputs).to receive(:new).and_return(samples) }
  after { FileUtils.rm_rf(dir) }

  def upload(bytes)
    file = Tempfile.new([ "upload", ".vcf.gz" ]).tap { |f| f.binmode; f.write(bytes); f.flush }
    ActionDispatch::Http::UploadedFile.new(tempfile: file, filename: "upload.vcf.gz")
  end

  def stored_run(**attrs)
    Job.create!(job_type: :vcf_file, status: :completed, input_sample: "human_vcf", sample_stored: true,
                created_at: 4.minutes.ago, completed_at: Time.current, source_build: nil, **attrs)
  end

  describe ".input_sample" do
    it "names the sample whose file the upload is, byte for byte, for the matching kind of job" do
      expect(described_class.input_sample(upload(sample_bytes), job_type: :vcf_file)).to eq("human_vcf")
      expect(described_class.input_sample(upload(sample_bytes), job_type: :file)).to be_nil
    end

    it "reads no checksum for a file of another size, and refuses one of the same size that differs" do
      allow(Digest::SHA256).to receive(:file).and_call_original
      expect(described_class.input_sample(upload(sample_bytes + "x"), job_type: :vcf_file)).to be_nil
      expect(Digest::SHA256).not_to have_received(:file)

      same_size = sample_bytes.dup.tap { |b| b[-2] = "Y" }
      expect(described_class.input_sample(upload(same_size), job_type: :vcf_file)).to be_nil
      expect(Digest::SHA256).to have_received(:file).once
    end
  end

  describe ".replayable" do
    it "opens the stored run when every setting that changes a result is the same, and runs otherwise" do
      stored = stored_run(phenotype_terms: [ "HP:0001250" ], pedigree_roles: { "NA12878" => "proband" })
      same = { phenotype_terms: [ "HP:0001250" ], pedigree_roles: { "NA12878" => "proband" }, genome_filename: "renamed.vcf.gz" }

      expect(described_class.replayable("human_vcf", job_type: :vcf_file, attrs: same)).to eq(stored)
      expect(described_class.replayable("human_vcf", job_type: :vcf_file, attrs: same.merge(phenotype_terms: []))).to be_nil
      expect(described_class.replayable("human_vcf", job_type: :vcf_file, attrs: same.merge(source_build: "GRCh37"))).to be_nil
    end

    it "runs a sample that has no stored run, or whose stored run is not finished" do
      expect(described_class.replayable("human_vcf", job_type: :vcf_file, attrs: {})).to be_nil
      stored_run.update!(status: :running, completed_at: nil)
      expect(described_class.replayable("human_vcf", job_type: :vcf_file, attrs: {})).to be_nil
    end
  end

  describe ".start! and .view" do
    it "plays the stages for SECONDS, then is a finished job that opens the stored run" do
      stored = stored_run
      job = described_class.start!(Job.create!(job_type: :vcf_file, status: :pending), stored)

      expect(job.reload.replay_of).to eq(stored)
      expect(job).to be_completed
      expect(job.results_ready?).to be(false)

      view = described_class.view(job, now: job.started_at + 4)
      expect(view).to include(status: "running", active: true, current_step: "Annotating variants", completed_at: nil)
      expect(view[:replay]).to include(stored_job_id: stored.job_id, title: "CEPH trio, chromosome 20", minutes: 4.0)

      travel_to(job.completed_at + 1) do
        expect(described_class.view(job)).to eq(replay: described_class.describe(stored))
        expect(job.results_ready?).to be(true)
      end
    end

    it "gives the stored run's own minutes, without its wait in the queue" do
      stored = stored_run
      stored.update!(started_at: stored.completed_at - 66.seconds)

      expect(described_class.describe(stored)).to include(minutes: 1.1)
    end

    it "presents a FASTA replay's comparison as building until the stages end" do
      stored = Job.create!(job_type: :file, status: :completed, input_sample: "fasta", sample_stored: true,
                           comparison_status: "completed", result_accession: "GCF_000146045.2", completed_at: Time.current)
      job = described_class.start!(Job.create!(job_type: :file, status: :pending), stored)

      expect(described_class.view(job, now: job.started_at + 1)).to include(comparison_status: "running")
      expect(job.comparison_status).to eq("completed")
    end
  end

  describe ".store!" do
    it "marks a finished real run, returns the one it replaces to retention and moves that run's replays" do
      old = stored_run
      replay = described_class.start!(Job.create!(job_type: :vcf_file, status: :pending), old)
      fresh = Job.create!(job_type: :vcf_file, status: :completed, input_sample: "human_vcf", completed_at: Time.current)

      expect(described_class.store!(fresh)).to eq([ old ])
      expect(fresh.reload).to be_sample_stored
      expect(old.reload).not_to be_sample_stored
      expect(replay.reload.replay_of).to eq(fresh)
      expect(described_class.stored_run("human_vcf")).to eq(fresh)
    end

    it "refuses a job that is not a finished real run of a sample file" do
      plain = Job.create!(job_type: :vcf_file, status: :completed, completed_at: Time.current)
      expect { described_class.store!(plain) }.to raise_error(described_class::NotStorable, /not a submission of a sample/)

      running = Job.create!(job_type: :vcf_file, status: :running, input_sample: "human_vcf")
      expect { described_class.store!(running) }.to raise_error(described_class::NotStorable, /has not finished/)

      replay = described_class.start!(Job.create!(job_type: :vcf_file, status: :pending), stored_run)
      travel_to(replay.completed_at + 1) do
        expect { described_class.store!(replay) }.to raise_error(described_class::NotStorable, /store a real run/)
      end

      wrong = Job.create!(job_type: :file, status: :completed, input_sample: "human_vcf", completed_at: Time.current)
      expect { described_class.store!(wrong) }.to raise_error(described_class::NotStorable, /not a human_vcf run/)
    end
  end

  it "is a public result: kept past retention and never shared" do
    stored = stored_run
    expect(PublicResults.public_job?(stored)).to be(true)
    expect(JobRetention.expires_at(stored)).to be_nil
    expect(JobShare.shareable?(stored)).to be(false)
    expect(PublicResults.public_job?(Job.create!(job_type: :vcf_file, status: :completed, completed_at: Time.current))).to be(false)
  end

  it "tells the forms which samples have a stored run" do
    expect(described_class.for_browser(%w[human_vcf]).dig("human_vcf", "stored_run")).to be(false)
    stored_run
    expect(described_class.for_browser(%w[human_vcf]).dig("human_vcf", "stored_run")).to be(true)
  end
end
