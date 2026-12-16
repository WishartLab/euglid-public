require "rails_helper"
require "zip"

# A FASTA submission that names an NCBI accession: the pipeline host downloads
# NCBI's package and the genome is taken out of it as from an uploaded ZIP. The
# bioservice is stubbed with what it does: write the package where it is told.
RSpec.describe GenomeAccessionFetch do
  around do |example|
    Dir.mktmpdir("accession_fetch") do |root|
      @uploads = Pathname.new(root)
      example.run
    end
  end

  before { allow(JobArtifacts).to receive(:uploads_root).and_return(@uploads) }

  let(:job) do
    Job.create!(job_id: "job_0123456789ab", job_type: :file, status: :running,
                genome_filename: "GCF_000146045.2", genome_accession: "GCF_000146045.2")
  end
  let(:job_dir) { @uploads.join(job.job_id) }
  let(:package) do
    { "README.md" => "NCBI Datasets",
      "ncbi_dataset/data/GCF_000146045.2/GCF_000146045.2_R64_genomic.fna" => ">NC_001133.9\nACGT\n",
      "ncbi_dataset/data/GCF_000146045.2/cds_from_genomic.fna" => ">cds\nATG\n" }
  end

  def ncbi_sends(entries)
    allow(BioServiceClient).to receive(:fetch_assembly) do |zip_path:, **|
      Zip::File.open(zip_path, create: true) do |zip|
        entries.each { |name, body| zip.get_output_stream(name) { |io| io.write(body) } }
      end
      { "success" => true, "zip_path" => zip_path, "organism_name" => "Saccharomyces cerevisiae S288C" }
    end
  end

  it "takes the genome out of NCBI's package and makes it the job's upload" do
    ncbi_sends(package)

    expect(described_class.new(job).fetch!).to be(true)

    job.reload
    expect(job.genome_file_path).to eq(job_dir.join("genome.fasta").to_s)
    expect(File.read(job.genome_file_path)).to eq(">NC_001133.9\nACGT\n")
    expect(Dir.children(job_dir)).to contain_exactly("genome.fasta", "orchestration.receipt.json")
    receipt = JSON.parse(File.read(job_dir.join("orchestration.receipt.json")))
    expect(receipt.dig("stages", "accession_download", "outcome")).to eq("completed")
    expect(BioServiceClient).to have_received(:fetch_assembly).with(
      accession: "GCF_000146045.2", zip_path: job_dir.join("ncbi-GCF_000146045.2.zip").to_s,
      max_sequence_length: UploadArchive::MAX_UNCOMPRESSED_GENOME_BYTES * 80 / 81
    )
  end

  it "says what it is doing on the job while it downloads" do
    allow(BioServiceClient).to receive(:fetch_assembly) do
      expect(job.reload.current_step).to eq("Downloading GCF_000146045.2 from NCBI")
      { "success" => false, "reason" => "unreachable", "error" => "NCBI could not be reached." }
    end

    described_class.new(job).fetch!
  end

  it "fails the job in the bioservice's words when NCBI has no such assembly" do
    allow(BioServiceClient).to receive(:fetch_assembly).and_return(
      "success" => false, "reason" => "not_found",
      "error" => "NCBI has no assembly GCF_000146045.2. Check the accession, including its version (the number after the dot)."
    )

    expect(described_class.new(job).fetch!).to be(false)

    expect(job.reload).to be_failed
    expect(job.error_message).to start_with("NCBI has no assembly GCF_000146045.2.")
    expect(job.completed_at).to be_present
    expect(job.genome_file_path).to be_nil
  end

  it "fails the job, naming the package, when it holds no genome" do
    ncbi_sends("README.md" => "NCBI Datasets")

    expect(described_class.new(job).fetch!).to be(false)

    expect(job.reload).to be_failed
    expect(job.error_message).to eq(
      "NCBI's package for GCF_000146045.2 could not be used: No FASTA file was found inside the ZIP archive."
    )
    expect(Dir.children(job_dir)).to eq([ "orchestration.receipt.json" ])
  end

  it "leaves a job cancelled during the download cancelled" do
    allow(BioServiceClient).to receive(:fetch_assembly) do
      job.update!(status: :cancelled)
      { "success" => false, "reason" => "unreachable", "error" => "NCBI did not send it." }
    end

    expect(described_class.new(job).fetch!).to be(false)
    expect(job.reload).to be_cancelled
    expect(job.error_message).to be_nil
  end

  it "stops quietly when cancelling removed the directory the download was going to" do
    allow(BioServiceClient).to receive(:fetch_assembly) do
      job.update!(status: :cancelled)
      raise BioServiceClient::Error.new("Bio service error 502", status: 502)
    end

    expect(described_class.new(job).fetch!).to be(false)
    expect(job.reload).to be_cancelled
  end

  it "raises anything unanticipated for the worker's retry" do
    allow(BioServiceClient).to receive(:fetch_assembly)
      .and_raise(BioServiceClient::Unavailable.new("Bio service unreachable"))

    expect { described_class.new(job).fetch! }.to raise_error(BioServiceClient::Unavailable)
    expect(job.reload).to be_running
  end

  describe ".valid?" do
    it "accepts GCF_ and GCA_ accessions with a version, after normalizing" do
      expect(described_class.valid?(described_class.normalize(" gca_964186695.1 "))).to be(true)
      expect(described_class.valid?("GCF_000146045")).to be(false)
      expect(described_class.valid?("GCF_000146045.2; rm -rf /")).to be(false)
      expect(described_class.valid?("NC_001224.1")).to be(false)
    end
  end
end
