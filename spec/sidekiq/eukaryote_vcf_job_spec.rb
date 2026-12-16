require "rails_helper"
require "tmpdir"

RSpec.describe EukaryoteVcfJob do
  include EukaryoteArtifactHelpers
  around do |example|
    Dir.mktmpdir("eukaryote_worker") do |dir|
      @root = dir
      example.run
    end
  end
  let(:bundle) { reference_bundle(@root) }
  let(:job) { Job.create!(job_type: :eukaryote_vcf, status: :queued, variant_reference_bundle: bundle) }

  it "validates and persists the artifact result before completing" do
    path = publish_eukaryote_artifacts(job, @root)
    job.update!(variant_manifest_path: nil)
    allow(BioServiceClient).to receive(:process_eukaryote_vcf).with(job).and_return(
      "success" => true, "artifacts" => { "eukaryote_manifest" => path })
    described_class.new.perform(job.job_id)
    expect(job.reload).to be_completed
    expect(job.variant_manifest_path).to eq(path)
    expect(job.analysis_run).to be_nil
  end

  it "does not complete a job whose index is missing" do
    path = publish_eukaryote_artifacts(job, @root)
    File.delete(File.join(File.dirname(path), "annotated.vcf.gz.csi"))
    allow(BioServiceClient).to receive(:process_eukaryote_vcf).and_return(
      "success" => true, "artifacts" => { "eukaryote_manifest" => path })
    expect { described_class.new.perform(job.job_id) }.to raise_error(EukaryoteVariantArtifacts::Unavailable)
    expect(job.reload).to be_running
    expect(job.error_detail).to start_with("EukaryoteVariantArtifacts::Unavailable")
  end

  # Final, and on our side: the bundle was usable when the file was submitted.
  it "fails at once, without a retry, when the chosen reference has become unusable" do
    bundle.update!(status: "building")
    expect(BioServiceClient).not_to receive(:process_eukaryote_vcf)

    expect { described_class.new.perform(job.job_id) }.not_to raise_error

    job.reload
    expect(job).to be_failed
    expect(job.error_message).to eq("The selected variant reference became unavailable before this file could be annotated.")
  end

  it "records a tool failure without producing a completed result" do
    allow(BioServiceClient).to receive(:process_eukaryote_vcf).and_return("success" => false, "error" => "REF mismatch")
    described_class.new.perform(job.job_id)
    expect(job.reload).to be_failed
    expect(job.error_message).to eq("REF mismatch")
  end

  it "does not complete a job whose reference gene track is missing" do
    path = publish_eukaryote_map(job, @root)
    File.delete(File.join(File.dirname(path), "map_genes", "0.json"))
    allow(BioServiceClient).to receive(:process_eukaryote_vcf).and_return(
      "success" => true, "artifacts" => { "eukaryote_manifest" => path })
    expect { described_class.new.perform(job.job_id) }.to raise_error(EukaryoteVariantArtifacts::Unavailable)
    expect(job.reload).to be_running
    expect(job.error_detail).to start_with("EukaryoteVariantArtifacts::Unavailable")
  end

  it "does not complete a job whose result tables are missing a part or predate the tables" do
    path = publish_eukaryote_artifacts(job, @root)
    File.delete(File.join(File.dirname(path), "tables", "transcripts", "part_000.parquet"))
    expect { EukaryoteVariantArtifacts.new(job).validate_manifest!(path) }
      .to raise_error(EukaryoteVariantArtifacts::Unavailable, /missing/)
    old = publish_eukaryote_artifacts(job, @root, schema: 1)
    expect { EukaryoteVariantArtifacts.new(job).validate_manifest!(old) }
      .to raise_error(EukaryoteVariantArtifacts::Unavailable, /predates the result tables/)
  end

  it "rejects artifacts outside the job directory, including symlinks" do
    path = publish_eukaryote_artifacts(job, @root)
    File.delete(File.join(File.dirname(path), "annotated.vcf.gz"))
    outside = File.join(@root, "foreign.vcf")
    File.write(outside, "foreign")
    File.symlink(outside, File.join(File.dirname(path), "annotated.vcf.gz"))
    expect { EukaryoteVariantArtifacts.new(job).validate_manifest!(path) }.to raise_error(EukaryoteVariantArtifacts::Unavailable)
  end

  it "prevents modification of published reference identity" do
    bundle.annotation_release = "new"
    expect(bundle.save).to be(false)
    expect(bundle.errors.full_messages.join).to include("immutable")
  end
end
