require "rails_helper"

RSpec.describe ExampleResult do
  around do |example|
    Dir.mktmpdir do |directory|
      @uploads_root = Pathname.new(directory)
      example.run
    end
  end

  def write_artifacts(job, names)
    directory = @uploads_root.join(job.job_id)
    FileUtils.mkdir_p(directory)
    names.each { |name| File.write(directory.join(name), "stored result") }
  end

  it "returns the configured completed FASTA comparison" do
    job = Job.create!(
      job_id: described_class.job_id_for("fasta"),
      job_type: :file,
      status: :completed,
      result_accession: "GCF_000146045.2",
      comparison_status: "completed"
    )
    write_artifacts(job, %w[comparison.json comparison.metadata.json])

    expect(described_class.fetch!("fasta", uploads_root: @uploads_root)).to eq(job)
  end

  it "refuses to publish a FASTA job whose stored comparison is incomplete" do
    Job.create!(
      job_id: described_class.job_id_for("fasta"),
      job_type: :file,
      status: :completed,
      result_accession: "GCF_000146045.2",
      comparison_status: "completed"
    )

    expect { described_class.fetch!("fasta", uploads_root: @uploads_root) }
      .to raise_error(described_class::Unavailable, /missing stored result artifacts/)
  end

  it "returns an artifact-backed completed VCF result" do
    job = Job.create!(
      job_id: described_class.job_id_for("vcf"),
      job_type: :vcf_file,
      status: :completed
    )
    names = described_class::CONFIG.fetch("vcf").fetch(:required_artifacts)
    write_artifacts(job, names)

    expect(described_class.fetch!("vcf", uploads_root: @uploads_root)).to eq(job)
  end

  describe "the other-eukaryote example" do
    let(:job) { Job.create!(job_type: :eukaryote_vcf, status: :completed) }

    before do
      allow(ENV).to receive(:[]).and_call_original
      allow(ENV).to receive(:[]).with("EXAMPLE_EUKARYOTE_VCF_JOB_ID").and_return(job.job_id)
    end

    it "publishes a completed run whose result is in the table format" do
      allow(EukaryoteVariantArtifacts).to receive(:new).with(job)
        .and_return(instance_double(EukaryoteVariantArtifacts, upgraded?: true))

      expect(described_class.fetch!("eukaryote_vcf")).to eq(job)
      expect(described_class.public_job?(job)).to be(true)
      expect(described_class.public_job_ids).to include(job.job_id)
    end

    it "refuses a result that would have to be upgraded on the visitor's first click" do
      allow(EukaryoteVariantArtifacts).to receive(:new).with(job)
        .and_return(instance_double(EukaryoteVariantArtifacts, upgraded?: false))

      expect { described_class.fetch!("eukaryote_vcf") }
        .to raise_error(described_class::Unavailable, /predates the result tables/)
    end

    it "refuses a run whose result files are gone" do
      expect { described_class.fetch!("eukaryote_vcf") }
        .to raise_error(described_class::Unavailable, /result is unavailable/)
    end

    it "describes the Arabidopsis run it was written for, and no other" do
      published = Job.create!(job_id: "job_37cded9cf4cd", job_type: :eukaryote_vcf, status: :completed)
      allow(ENV).to receive(:[]).with("EXAMPLE_EUKARYOTE_VCF_JOB_ID").and_return(published.job_id)
      expect(described_class.note_for(published)).to include("1001 Genomes Project", "Col-0", "as published")

      allow(ENV).to receive(:[]).with("EXAMPLE_EUKARYOTE_VCF_JOB_ID").and_return(job.job_id)
      expect(described_class.note_for(published)).to be_nil
    end

    it "is not offered until a run is configured, even outside production" do
      allow(ENV).to receive(:[]).with("EXAMPLE_EUKARYOTE_VCF_JOB_ID").and_return(nil)

      expect(described_class.configured?("eukaryote_vcf")).to be(false)
      expect(described_class.configured?("vcf")).to be(true)
      expect(described_class.path_for("eukaryote_vcf")).to eq("/examples/eukaryote_vcf/results")
    end
  end

  it "does not make an ordinary completed job public" do
    ordinary = Job.create!(job_type: :file, status: :completed)
    published = Job.create!(
      job_id: described_class.job_id_for("fasta"),
      job_type: :file,
      status: :completed
    )

    expect(described_class.public_job?(ordinary)).to be(false)
    expect(described_class.public_job?(published)).to be(true)
  end

  it "describes the example it was written for, and no other run" do
    job = Job.create!(job_id: "job_75badd4a7513", job_type: :vcf_file, status: :completed)
    allow(ENV).to receive(:[]).and_call_original
    allow(ENV).to receive(:[]).with("EXAMPLE_VCF_JOB_ID").and_return("job_75badd4a7513")
    expect(described_class.note_for(job)).to include("NA12878 is not a patient")

    allow(ENV).to receive(:[]).with("EXAMPLE_VCF_JOB_ID").and_return("job_another00001")
    expect(described_class.note_for(job)).to be_nil
    expect(described_class.note_for(Job.create!(job_id: "job_another00001", job_type: :vcf_file, status: :completed))).to be_nil
  end
end
