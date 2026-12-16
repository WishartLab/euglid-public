require "rails_helper"
require "tmpdir"

RSpec.describe "Other-eukaryote result jobs" do
  include EukaryoteArtifactHelpers
  around do |example|
    Dir.mktmpdir("eukaryote_result_jobs") do |dir|
      @root = dir
      example.run
    end
  end
  let(:bundle) { reference_bundle(@root) }
  let(:job) { Job.create!(job_type: :eukaryote_vcf, status: :completed, variant_reference_bundle: bundle) }

  describe EukaryoteResultUpgradeJob do
    it "upgrades a JSON-page result on the pipeline host and checks what it published" do
      path = publish_eukaryote_artifacts(job, @root, schema: 1)
      allow(BioServiceClient).to receive(:upgrade_eukaryote_result).with(job) do
        publish_eukaryote_artifacts(job, @root)
        { "success" => true, "manifest_path" => path }
      end
      described_class.new.perform(job.job_id)
      expect(EukaryoteVariantArtifacts.new(job)).to be_upgraded
    end

    it "does nothing for a result that already has its tables" do
      publish_eukaryote_artifacts(job, @root)
      expect(BioServiceClient).not_to receive(:upgrade_eukaryote_result)
      described_class.new.perform(job.job_id)
    end

    it "raises on a failed upgrade so Sidekiq retries it, and leaves the result readable as before" do
      publish_eukaryote_artifacts(job, @root, schema: 1)
      allow(BioServiceClient).to receive(:upgrade_eukaryote_result).and_return("success" => false, "error" => "checksum failed")
      expect { described_class.new.perform(job.job_id) }.to raise_error(BioServiceClient::Error, "checksum failed")
      expect(EukaryoteVariantArtifacts.new(job)).not_to be_upgraded
    end

    it "queues one upgrade however many reads notice the old result" do
      allow(Rails).to receive(:cache).and_return(ActiveSupport::Cache::MemoryStore.new)
      allow(described_class).to receive(:perform_async)
      expect(3.times.map { described_class.enqueue_once(job) }).to eq([ true, false, false ])
      expect(described_class).to have_received(:perform_async).once
    end
  end

  describe EukaryoteVariantExportJob do
    let(:selection) { job.eukaryote_variant_selections.create!(filter_digest: "d", filters: { "gene" => "PAU8" }, export_status: "queued") }

    it "records the filtered VCF the pipeline host wrote inside the job's result directory" do
      path = publish_eukaryote_artifacts(job, @root)
      export = File.join(File.dirname(path), "exports", "selection_#{selection.id}.vcf.gz")
      allow(BioServiceClient).to receive(:export_eukaryote_selection).with(selection) do
        FileUtils.mkdir_p(File.dirname(export))
        File.write(export, "vcf")
        File.write("#{export}.csi", "csi")
        { "success" => true, "path" => export }
      end
      described_class.new.perform(selection.id)
      expect(selection.reload).to have_attributes(export_status: "completed", export_path: export)
      expect(selection).to be_export_ready
    end

    it "marks the export failed, with the reason, when the pipeline host refuses or writes elsewhere" do
      publish_eukaryote_artifacts(job, @root)
      allow(BioServiceClient).to receive(:export_eukaryote_selection).and_return("success" => false, "error" => "Annotated VCF checksum failed")
      expect { described_class.new.perform(selection.id) }.to raise_error(BioServiceClient::Error)
      expect(selection.reload).to have_attributes(export_status: "failed", export_error: "Annotated VCF checksum failed")

      outside = File.join(@root, "elsewhere.vcf.gz")
      File.write(outside, "vcf")
      File.write("#{outside}.csi", "csi")
      allow(BioServiceClient).to receive(:export_eukaryote_selection).and_return("success" => true, "path" => outside)
      expect { described_class.new.perform(selection.id) }.to raise_error(EukaryoteVariantArtifacts::Unavailable)
      expect(selection.reload.export_status).to eq("failed")
      expect(selection.export_path).to be_nil
    end
  end

  describe EukaryoteVariantSelectionJob do
    it "finishes a selection job queued before selections became filters without doing anything" do
      expect(BioServiceClient).not_to receive(:post)
      expect { described_class.new.perform(1) }.not_to raise_error
    end
  end
end
