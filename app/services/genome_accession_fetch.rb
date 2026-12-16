# A FASTA submission that names an NCBI assembly accession instead of uploading
# a file (docs/FASTA_PIPELINE.md, "An NCBI accession instead of a file").
#
# The request only records the accession (jobs.genome_accession). FileAnnotationJob
# calls #fetch! before matching: the pipeline host downloads the package NCBI
# would have given the submitter (BioServiceClient.fetch_assembly) into the job's
# upload directory, and the genome is taken out of it exactly as from an
# uploaded ZIP (UploadArchive). From there it is any other FASTA submission.
class GenomeAccessionFetch
  # GCF_ (RefSeq) or GCA_ (GenBank), nine digits, and the version after the dot,
  # as the bioservice checks it (tools/NCBIDatasets.ASSEMBLY_ACCESSION) and the
  # form does (ImprovedFileUploadForm).
  FORMAT = /\AGC[AF]_\d{9}\.\d+\z/

  def self.normalize(text)
    text.to_s.strip.upcase
  end

  def self.valid?(accession)
    FORMAT.match?(accession.to_s)
  end

  # In bases: the genome must fit UploadArchive's ceiling once written out as
  # NCBI writes it, a newline after every 80 bases.
  def self.max_sequence_length
    UploadArchive::MAX_UNCOMPRESSED_GENOME_BYTES * 80 / 81
  end

  def initialize(job)
    @job = job
    @accession = job.genome_accession
  end

  # True once the genome is the job's genome_file_path. False when the job was
  # failed here, in words for the submitter, or was cancelled meanwhile: the
  # caller then stops. Anything else (the bioservice out of reach, NCBI refusing
  # our own request) raises, for the worker's retry.
  def fetch!
    dir = JobArtifacts.uploads_root.join(@job.job_id)
    zip = dir.join("ncbi-#{@accession}.zip")
    FileUtils.mkdir_p(dir)
    @job.update!(current_step: "Downloading #{@accession} from NCBI")
    answer = SubmissionRunReceipt.measure(@job, "accession_download") do
      BioServiceClient.fetch_assembly(accession: @accession, zip_path: zip.to_s,
                                      max_sequence_length: self.class.max_sequence_length)
    end
    return false if @job.reload.cancelled?
    return fail!(answer["error"].presence || "NCBI did not send #{@accession}.") unless answer["success"]

    @job.update!(current_step: "Taking the genome out of NCBI's package")
    genome = UploadArchive.extract_genome(zip, dir)
    UploadArchive.reject_unless_fasta!(genome)
    @job.update!(genome_file_path: genome.to_s)
    true
  rescue UploadArchive::Rejected => e
    fail!("NCBI's package for #{@accession} could not be used: #{e.message}")
  rescue BioServiceClient::Error
    # Cancelling removes the directory the download was being written to, and
    # the bioservice then answers with an error; the job stays cancelled.
    return false if @job.reload.cancelled?

    raise
  ensure
    FileUtils.rm_f(zip) if zip
  end

  private

  # Conditional, so a submission cancelled meanwhile stays cancelled.
  def fail!(message)
    now = Time.current
    Job.where(id: @job.id, status: Job::ACTIVE_STATUSES)
       .update_all(status: "failed", error_message: message, completed_at: now, updated_at: now)
    @job.reload
    false
  end
end
