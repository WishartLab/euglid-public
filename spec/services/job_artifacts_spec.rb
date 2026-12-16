require "rails_helper"

# Jobs were recorded under Rails.root, the release directory's real path, until
# 2026-11-26; Capistrano removes a release after five newer deploys, and those
# jobs then pointed at a directory that was gone.
RSpec.describe JobArtifacts do
  around do |example|
    Dir.mktmpdir("job_artifacts") do |root|
      @root = Pathname.new(root)
      @shared = @root.join("shared", "uploads")
      FileUtils.mkdir_p(@shared)
      example.run
    end
  end

  before do
    allow(ENV).to receive(:[]).and_call_original
    allow(ENV).to receive(:[]).with("UPLOADS_DIR").and_return(@shared.to_s)
  end

  let(:job) { Job.new(job_id: "job_0123456789ab", job_type: :file) }
  let(:gone_release) { @root.join("releases", "20261023201355", "data", "uploads", job.job_id) }

  it "finds the directory of a submission named by accession before its genome is downloaded" do
    FileUtils.mkdir_p(@shared.join(job.job_id))
    File.write(@shared.join(job.job_id, "ncbi-GCF_000146045.2.zip.partial.zip"), "PK")

    job.genome_accession = "GCF_000146045.2"
    expect(described_class.upload_dir(job)).to eq(@shared.join(job.job_id).to_s)
    expect(described_class.remove!(job)).to be(true)
    expect(File.exist?(@shared.join(job.job_id))).to be(false)
    expect(described_class.upload_dir(job)).to be_nil
  end

  it "makes job directories under UPLOADS_DIR" do
    expect(described_class.uploads_root).to eq(@shared)
    expect(described_class.upload_roots).to include(@shared.expand_path, Rails.root.join("data", "uploads").expand_path)
  end

  it "finds a job recorded under a removed release in the shared directory" do
    FileUtils.mkdir_p(@shared.join(job.job_id, "norm"))
    File.write(@shared.join(job.job_id, "submission.cgview.json"), "{}")
    File.write(@shared.join(job.job_id, "norm", "normalized.vcf.gz"), "x")
    job.genome_file_path = gone_release.join("genome.fasta.gz").to_s # purged after the comparison

    expect(described_class.upload_dir(job)).to eq(@shared.join(job.job_id).to_s)
    expect(described_class.locate(gone_release.join("norm", "normalized.vcf.gz").to_s, job))
      .to eq(@shared.join(job.job_id, "norm", "normalized.vcf.gz").to_s)
  end

  it "keeps a recorded path that still resolves, and one it cannot place" do
    FileUtils.mkdir_p(gone_release)
    File.write(gone_release.join("variants.vcf.gz"), "x")
    job.genome_file_path = gone_release.join("variants.vcf.gz").to_s

    expect(described_class.upload_dir(job)).to eq(gone_release.to_s)
    expect(described_class.locate(job.genome_file_path, job)).to eq(job.genome_file_path)
    expect(described_class.locate("/nowhere/else.vcf.gz", job)).to eq("/nowhere/else.vcf.gz")
    expect(described_class.locate(nil, job)).to be_nil
  end

  # Three files are merged before any path is recorded, so a trio that failed or
  # was cancelled before that left its VCFs behind when the job was removed.
  it "finds and removes the directory of a trio that never recorded a path" do
    job.job_type = :vcf_file
    FileUtils.mkdir_p(@shared.join(job.job_id))
    File.write(@shared.join(job.job_id, "proband.vcf.gz"), "x")
    FileUtils.mkdir_p(@shared.join("job_another"))

    expect(described_class.upload_dir(job)).to eq(@shared.join(job.job_id).to_s)
    expect(described_class.remove!(job)).to be(true)
    expect(@shared.children.map { |dir| dir.basename.to_s }).to eq([ "job_another" ])
    expect(described_class.upload_dir(job)).to be_nil
    expect(described_class.upload_dir(Job.new(job_id: "../uploads"))).to be_nil
  end

  it "still refuses a path outside a job's own uploads directory" do
    job.genome_file_path = @root.join("elsewhere", "genome.fasta").to_s
    expect(described_class.upload_dir(job)).to be_nil
  end
end
