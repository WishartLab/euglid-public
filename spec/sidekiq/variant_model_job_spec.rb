require "rails_helper"
require "tmpdir"

# The background half of "Model this variant": it calls the bioservice with what
# was asked, and every way it can end leaves the reader something to read.
RSpec.describe VariantModelJob do
  around do |example|
    Dir.mktmpdir do |dir|
      @root = dir
      example.run
    end
  end

  let(:job) do
    Job.create!(job_type: :vcf_file, status: :completed).tap do |j|
      upload = File.join(@root, "uploads", j.job_id)
      FileUtils.mkdir_p(upload)
      j.update!(genome_file_path: File.join(upload, "input.vcf.gz"))
    end
  end
  let(:run) do
    AnalysisRun.create!(job: job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
                        annotation_provider: AnalysisRun::PROVIDER_NATIVE, study_design: AnalysisRun::TRIO)
  end
  let(:dir) { File.join(@root, "uploads", job.job_id, "structures", "allele_7") }

  before do
    FileUtils.mkdir_p(dir)
    File.write(File.join(dir, "request.json"), JSON.generate(
      template: { file: "afdb/AF-Q07973-F1-v6/model.cif", chain: "A", residue: "303", ins_code: "" },
      ref: "CYS", alt: "SER", fingerprint: "fp-1"
    ))
    File.write(File.join(dir, "building"), "")
  end

  def error = JSON.parse(File.read(File.join(dir, "error.json")))["message"]

  it "asks the bioservice for exactly what was requested, and clears the marker" do
    expect(BioServiceClient).to receive(:model_variant).with(
      template: "afdb/AF-Q07973-F1-v6/model.cif", chain: "A", residue: "303", ins_code: "",
      ref_aa: "CYS", alt_aa: "SER", out_dir: File.join(dir, "model"), fingerprint: "fp-1"
    ).and_return({ "fingerprint" => "fp-1" })

    described_class.new.perform(run.id, 7)

    expect(File).not_to exist(File.join(dir, "building"))
    expect(File).not_to exist(File.join(dir, "error.json"))
  end

  it "keeps the bioservice's reason when the variant cannot be modelled" do
    allow(BioServiceClient).to receive(:model_variant)
      .and_raise(BioServiceClient::Error.new("HTTP 422", status: 422, detail: "the template has GLY at residue 303, not CYS"))

    described_class.new.perform(run.id, 7)

    expect(error).to eq("This variant cannot be modelled: the template has GLY at residue 303, not CYS.")
    expect(File).not_to exist(File.join(dir, "building"))
  end

  it "says so, without the internal detail, when the build fails" do
    allow(BioServiceClient).to receive(:model_variant)
      .and_raise(BioServiceClient::Error.new("HTTP 500", status: 500, detail: "The model could not be built: RuntimeError"))

    described_class.new.perform(run.id, 7)

    expect(error).to start_with("The model could not be built. Please try again")
  end

  it "says so when the pipeline host cannot be reached" do
    allow(BioServiceClient).to receive(:model_variant).and_raise(BioServiceClient::Unavailable, "refused")

    described_class.new.perform(run.id, 7)

    expect(error).to start_with("The model could not be built")
  end

  it "leaves a message even for an unexpected error" do
    allow(BioServiceClient).to receive(:model_variant).and_raise(Errno::ENOSPC)

    described_class.new.perform(run.id, 7)

    expect(error).to eq("The model could not be built. Please try again.")
    expect(File).not_to exist(File.join(dir, "building"))
  end

  it "does nothing for a run that is gone" do
    expect(BioServiceClient).not_to receive(:model_variant)
    described_class.new.perform(0, 7)
  end
end
