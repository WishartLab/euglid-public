require "rails_helper"
require "tempfile"
require "zlib"
require "zip"

RSpec.describe "FASTA job uploads", type: :request do
  before do
    allow(FileAnnotationJob).to receive(:perform_async)
  end

  after do
    JobArtifacts.remove!(@job) if @job
  end

  FASTA = ">chr1\nACGT\n>chr2\nTGCA\n".freeze

  # entries: { "path/in/archive.fna" => contents }
  def build_zip(entries)
    tempfile = Tempfile.new([ "genome", ".zip" ])
    tempfile.close
    FileUtils.rm_f(tempfile.path)
    Zip::File.open(tempfile.path, create: true) do |zip|
      entries.each { |name, body| zip.get_output_stream(name) { |e| e.write(body) } }
    end
    tempfile
  end

  def upload_zip(tempfile, name: "assembly.zip")
    Rack::Test::UploadedFile.new(tempfile.path, "application/zip", original_filename: name)
  end

  def post_genome(upload)
    post "/api/jobs/file", params: { genome_file: upload, precheck: true }
  end

  def created_job
    @job = Job.find_by!(job_id: JSON.parse(response.body).fetch("job_id"))
  end

  it "stores gzip content with a gzip-aware canonical path" do
    tempfile = Tempfile.new([ "genome", ".fna.gz" ])
    tempfile.close
    Zlib::GzipWriter.open(tempfile.path) { |gz| gz.write(FASTA) }
    upload = Rack::Test::UploadedFile.new(
      tempfile.path, "application/gzip", original_filename: "assembly.fna.gz"
    )

    post "/api/jobs/file", params: { genome_file: upload, precheck: true }

    expect(response).to have_http_status(:created)
    created_job
    expect(@job.genome_file_path).to end_with("/genome.fasta.gz")
    expect(File.binread(@job.genome_file_path, 2)).to eq("\x1F\x8B".b)
    expect(FileAnnotationJob).to have_received(:perform_async).with(@job.job_id)
  ensure
    tempfile&.close!
  end

  it "records that the genome is not to be sent to Hugging Face, only when asked" do
    { "true" => true, "1" => true, "false" => false, nil => false }.each do |given, recorded|
      tempfile = Tempfile.new([ "genome", ".fna.gz" ])
      tempfile.close
      Zlib::GzipWriter.open(tempfile.path) { |gz| gz.write(FASTA) }
      upload = Rack::Test::UploadedFile.new(tempfile.path, "application/gzip", original_filename: "assembly.fna.gz")

      post "/api/jobs/file", params: { genome_file: upload, precheck: true, helixer_opt_out: given }.compact

      expect(response).to have_http_status(:created)
      expect(created_job.helixer_opt_out).to be(recorded), "helixer_opt_out=#{given.inspect}"
      JobArtifacts.remove!(@job)
      tempfile.close!
    end
  end

  describe "content that is not FASTA" do
    # Gzipped unless `gzip: false`: plain FASTA is refused before its content is read.
    def upload_bytes(bytes, name: "genome.fa.gz", gzip: true)
      tempfile = Tempfile.new([ "upload", File.extname(name) ])
      tempfile.binmode
      tempfile.write(gzip ? ActiveSupport::Gzip.compress(bytes) : bytes)
      tempfile.close
      (@tempfiles ||= []) << tempfile
      Rack::Test::UploadedFile.new(tempfile.path, "application/octet-stream", original_filename: name)
    end

    after { @tempfiles&.each(&:close!) }

    def rejection
      expect(response).to have_http_status(:unprocessable_content)
      expect(Job.count).to eq(0)
      JSON.parse(response.body)["error"]
    end

    it "names an image uploaded under a FASTA name, and keeps nothing" do
      uploads = Rails.root.join("data", "uploads")
      before = Dir.exist?(uploads) ? Dir.children(uploads) : []

      post_genome(upload_bytes("\x89PNG\r\n\x1A\n\x00\x00\x00\rIHDR".b))

      expect(rejection).to eq(
        "This file looks like a PNG image, not a genome FASTA. " \
        "A FASTA file is text whose first line starts with “>”, such as “>chr1”."
      )
      expect(Dir.children(uploads) - before).to be_empty
    end

    it "reads a gzip upload's content, not its compressed bytes" do
      post_genome(upload_bytes("@read1\nACGT\n+\nIIII\n", name: "reads.fa.gz"))

      expect(rejection).to start_with("This file looks like FASTQ sequencing reads, not a genome FASTA.")
    end

    it "checks the genome taken out of a ZIP archive" do
      zip = build_zip("assembly/genome.fna" => "\xFF\xD8\xFF\xE0JFIF".b)

      post_genome(upload_zip(zip))

      expect(rejection).to start_with("This file looks like a JPEG image")
    ensure
      zip&.unlink
    end

    it "rejects text without a header, an empty file and an unreadable gzip" do
      post_genome(upload_bytes("ACGTACGT\n"))
      expect(rejection).to start_with("This file is not a genome FASTA. A FASTA file is text")

      post_genome(upload_bytes(""))
      expect(rejection).to eq("The genome file is empty.")

      post_genome(upload_bytes("\x1F\x8B\x08\x00garbage".b, gzip: false))
      expect(rejection).to start_with("The gzip file could not be read.")
    end

    it "refuses a plain FASTA by its name, and plain bytes under a .gz name by their content" do
      post_genome(upload_bytes(FASTA, name: "genome.fa", gzip: false))
      expect(response).to have_http_status(:bad_request)
      expect(Job.count).to eq(0)
      expect(JSON.parse(response.body)["error"]).to start_with("Invalid genome file. Genomes are accepted compressed only")

      post_genome(upload_bytes(FASTA, gzip: false))
      expect(rejection).to eq("This FASTA is not compressed. Genomes are accepted compressed only: " \
                              "gzip it (.fa.gz, .fna.gz), or upload a .zip such as an NCBI datasets download.")

      # Plain bytes that are not a FASTA either are named for what they are.
      post_genome(upload_bytes("\x89PNG\r\n\x1A\n".b, gzip: false))
      expect(rejection).to start_with("This file looks like a PNG image, not a genome FASTA.")
    end

    it "accepts blank lines before the first header" do
      post_genome(upload_bytes("\n\r\n>chr1\nACGT\n"))

      expect(response).to have_http_status(:created)
      created_job
    end
  end

  describe "ZIP archives" do
    it "extracts one plain FASTA from a ZIP into the canonical job path" do
      zip = build_zip("assembly/sequence.fna" => FASTA)
      post_genome(upload_zip(zip))

      expect(response).to have_http_status(:created)
      created_job
      expect(@job.genome_file_path).to end_with("/genome.fasta")
      expect(File.read(@job.genome_file_path)).to eq(FASTA)
      # The archive itself is scratch and must not survive as a second "genome".
      expect(File.exist?(File.join(File.dirname(@job.genome_file_path), "upload.zip"))).to be(false)
    ensure
      zip&.unlink
    end

    it "keeps a gzipped entry compressed" do
      gz = Zlib::Deflate.new(Zlib::DEFAULT_COMPRESSION, Zlib::MAX_WBITS + 16)
      body = gz.deflate(FASTA, Zlib::FINISH); gz.close
      zip = build_zip("assembly/sequence.fna.gz" => body)

      post_genome(upload_zip(zip))

      expect(response).to have_http_status(:created)
      created_job
      expect(@job.genome_file_path).to end_with("/genome.fasta.gz")
      expect(File.binread(@job.genome_file_path, 2)).to eq("\x1F\x8B".b)
    ensure
      zip&.unlink
    end

    # The whole point of the NCBI-aware selection: `datasets download` ships the
    # assembly beside FASTAs derived from it. Picking cds_from_genomic.fna would
    # annotate coding sequences as if they were chromosomes.
    it "picks the assembly out of an NCBI datasets archive, not its derivatives" do
      dir = "ncbi_dataset/data/GCF_000146045.2"
      zip = build_zip(
        "#{dir}/GCF_000146045.2_R64_genomic.fna" => FASTA,
        "#{dir}/cds_from_genomic.fna"            => ">cds1\nATGA\n",
        "#{dir}/rna_from_genomic.fna"            => ">rna1\nAUGA\n",
        "#{dir}/protein.faa"                     => ">p1\nMKV\n",
        "ncbi_dataset/data/assembly_data_report.jsonl" => "{}\n",
        "README.md"                              => "readme\n"
      )

      post_genome(upload_zip(zip, name: "ncbi_dataset.zip"))

      expect(response).to have_http_status(:created)
      created_job
      expect(File.read(@job.genome_file_path)).to eq(FASTA)
    ensure
      zip&.unlink
    end

    # What `datasets download` gives without --assembly-source: one assembly under
    # its GenBank and RefSeq accessions. Rejecting it as "two genomes" was a 500
    # for a real user on 2026-10-02.
    it "takes the RefSeq copy when an NCBI archive holds an assembly's GenBank/RefSeq pair" do
      refseq = ">NC_000001.1\nACGT\n"
      zip = build_zip(
        "ncbi_dataset/data/GCA_026168435.1/GCA_026168435.1_ASM2616843v1_genomic.fna" => ">CM000001.1\nACGT\n",
        "ncbi_dataset/data/GCF_026168435.1/GCF_026168435.1_ASM2616843v1_genomic.fna" => refseq,
        "ncbi_dataset/data/GCF_026168435.1/cds_from_genomic.fna" => ">cds1\nATGA\n"
      )

      post_genome(upload_zip(zip, name: "ncbi_dataset (2).zip"))

      expect(response).to have_http_status(:created)
      created_job
      expect(File.read(@job.genome_file_path)).to eq(refseq)
    ensure
      zip&.unlink
    end

    it "does not pair a GenBank and a RefSeq assembly that are different accessions" do
      zip = build_zip(
        "a/GCA_000001.1_asm_genomic.fna" => FASTA,
        "b/GCF_000002.1_asm_genomic.fna" => ">chrX\nGGGG\n"
      )

      post_genome(upload_zip(zip))

      expect(response).to have_http_status(:unprocessable_content)
      expect(Job.count).to eq(0)
    ensure
      zip&.unlink
    end

    it "rejects an archive holding two different assemblies rather than guessing" do
      zip = build_zip(
        "a/GCF_000001_asm_genomic.fna" => FASTA,
        "b/GCF_000002_asm_genomic.fna" => ">chrX\nGGGG\n"
      )

      post_genome(upload_zip(zip))

      expect(response).to have_http_status(:unprocessable_content)
      expect(JSON.parse(response.body)["error"]).to eq(
        "The ZIP archive holds more than one genome FASTA " \
        "(GCF_000001_asm_genomic.fna, GCF_000002_asm_genomic.fna). " \
        "Upload an archive with a single assembly."
      )
      expect(Job.count).to eq(0)
    ensure
      zip&.unlink
    end

    it "rejects an archive with no FASTA at all" do
      zip = build_zip("README.md" => "nothing here\n")

      post_genome(upload_zip(zip))

      expect(response).to have_http_status(:unprocessable_content)
      expect(JSON.parse(response.body)["error"]).to eq("No FASTA file was found inside the ZIP archive.")
      expect(Job.count).to eq(0)
    ensure
      zip&.unlink
    end

    it "rejects a truncated or corrupt ZIP as the upload's fault, not the server's" do
      tempfile = Tempfile.new([ "genome", ".zip" ])
      tempfile.binmode
      tempfile.write("PK\x03\x04".b + "not really a zip".b)
      tempfile.close

      post_genome(upload_zip(tempfile))

      expect(response).to have_http_status(:unprocessable_content)
      expect(JSON.parse(response.body)["error"]).to start_with("The ZIP archive could not be read.")
      expect(Job.count).to eq(0)
    ensure
      tempfile&.close!
    end

    it "refuses an entry that expands past the size ceiling, leaving nothing behind" do
      stub_const("UploadArchive::MAX_UNCOMPRESSED_GENOME_BYTES", 16)
      zip = build_zip("assembly/sequence.fna" => FASTA)   # comfortably over 16 bytes
      uploads = Rails.root.join("data", "uploads")
      before = Dir.exist?(uploads) ? Dir.children(uploads) : []

      post_genome(upload_zip(zip))

      expect(response).to have_http_status(:unprocessable_content)
      expect(JSON.parse(response.body)["error"]).to include("expands beyond the")
      # cleanup_failed_creation ran: no job row, and no new upload dir left holding
      # a truncated genome for the pipeline to find later.
      expect(Job.count).to eq(0)
      expect(Dir.children(uploads) - before).to be_empty
    ensure
      zip&.unlink
    end

    # Only UploadRejected messages reach the client. Anything else is a server
    # fault, and its text can name hosts, paths or adapters.
    it "does not leak an unexpected error to the client" do
      allow(FileAnnotationJob).to receive(:perform_async)
        .and_raise(RuntimeError, "Error connecting to Redis on 10.0.0.9:6379")
      zip = build_zip("assembly/sequence.fna" => FASTA)

      post_genome(upload_zip(zip))

      expect(response).to have_http_status(:internal_server_error)
      expect(response.body).not_to include("Redis")
      expect(JSON.parse(response.body)["error"]).to eq(
        "Unable to create the job. Please try again or contact an administrator."
      )
      expect(Job.count).to eq(0)
    ensure
      zip&.unlink
    end
  end
end
