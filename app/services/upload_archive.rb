# Taking a genome or a VCF out of a ZIP, and checking that a genome is a FASTA.
#
# Shared by the upload endpoints (Api::JobsController) and by
# GenomeAccessionFetch, which takes the genome out of the package NCBI sends for
# an accession exactly as from a package a submitter uploads.
# app/javascript/lib/genome_file_check.js makes the same genome checks in the
# browser before an upload starts; keep its rules and sentences in step.
module UploadArchive
  module_function

  # Something wrong with the file the submitter sent, not with the server. The
  # message is written for them and names nothing but their own file, so the
  # upload endpoints return it as-is with a 422 (Api::JobsController::UploadRejected
  # is this class), and GenomeAccessionFetch fails the job with it.
  class Rejected < StandardError; end

  ZIP_FASTA_EXTENSIONS = %w[
    .fa .fasta .fas .fna
    .fa.gz .fasta.gz .fas.gz .fna.gz
    .fa.gzip .fasta.gzip .fas.gzip .fna.gzip
  ].freeze

  # An NCBI `datasets download` archive ships the assembly next to FASTAs derived
  # from it. Those are not the genome, and picking one would annotate coding
  # sequences as if they were chromosomes. (protein.faa needs no rule — `.faa` was
  # never in ZIP_FASTA_EXTENSIONS.)
  NCBI_DERIVED_FASTA = /\A(cds_from_genomic|rna_from_genomic|rna)\./i

  # The assembly itself, as NCBI names it: <accession>_<asm_name>_genomic.fna.
  NCBI_PRIMARY_FASTA = /_genomic\.f(a|as|asta|na)(\.gz|\.gzip)?\z/i

  # Ceiling on what one ZIP entry may expand to. A zip bomb is a small upload that
  # decompresses without bound, so this is the guard that matters. GRCh38 is ~3.1 GB
  # uncompressed, so the default leaves real assemblies ample room.
  MAX_UNCOMPRESSED_GENOME_BYTES =
    ENV.fetch("MAX_UNCOMPRESSED_GENOME_BYTES", 10 * 1024**3).to_i

  # Entries are inflated in pieces this large. The data volume is a FUSE mount
  # (mergerfs), where small writes cost: on production, extracting 1 GB from a
  # ZIP in rubyzip's 64 KB reads took 18 s against 9 s in 4 MB ones.
  EXTRACT_CHUNK_BYTES = 4 * 1024 * 1024

  # Files people upload by mistake under a FASTA name, by their first bytes.
  NOT_FASTA = {
    "\x89PNG".b => "a PNG image",
    "\xFF\xD8\xFF".b => "a JPEG image",
    "GIF8".b => "a GIF image",
    "%PDF".b => "a PDF document",
    "BAM\x01".b => "a BAM alignment file",
    "##fileformat=VCF".b => "a VCF variant file",
    "##gff-version".b => "a GFF annotation file",
    "@".b => "FASTQ sequencing reads"
  }.freeze

  # The genome in the ZIP at zip_path, written to job_dir as genome.fasta (or
  # genome.fasta.gz when the entry is gzipped). Returns its path.
  def extract_genome(zip_path, job_dir)
    require "zip"

    begin
      Zip::File.open(zip_path.to_s) do |zip|
        entry = select_genome_entry(zip)
        compressed = entry.name.downcase.end_with?(".gz", ".gzip")
        dest = Pathname(job_dir).join(compressed ? "genome.fasta.gz" : "genome.fasta")
        extract_entry!(entry, dest, limit: MAX_UNCOMPRESSED_GENOME_BYTES, what: "The genome in the ZIP archive")
        dest
      end
    rescue Zip::Error
      # Inside the begin so a failed `require` surfaces as itself, not as a
      # NameError from evaluating Zip::Error.
      raise Rejected, "The ZIP archive could not be read. Check that the download finished and try again."
    end
  end

  # Which entry in the archive is the genome.
  #
  # A hand-rolled ZIP holds exactly one FASTA and is taken as-is. An NCBI archive
  # holds the assembly plus its derivatives, which are dropped first. If more than
  # one true assembly still remains the archive is genuinely ambiguous — two
  # different genomes in one file — so it is rejected by name rather than guessed
  # at, because silently picking one would annotate the wrong organism.
  #
  # The one exception is a GenBank/RefSeq pair. `datasets download` without
  # `--assembly-source` ships GCA_<n>_<asm>_genomic.fna and GCF_<n>_<asm>_genomic.fna
  # side by side: one assembly under two accessions. The RefSeq copy is taken,
  # since the references it will be matched against are RefSeq builds.
  def select_genome_entry(zip)
    candidates = zip.entries
                    .reject { |e| e.directory? || e.name.start_with?("__MACOSX") }
                    .select { |e| ZIP_FASTA_EXTENSIONS.any? { |ext| e.name.downcase.end_with?(ext) } }
                    .reject { |e| NCBI_DERIVED_FASTA.match?(File.basename(e.name)) }

    raise Rejected, "No FASTA file was found inside the ZIP archive." if candidates.empty?
    return candidates.first if candidates.one?

    primary = candidates.select { |e| NCBI_PRIMARY_FASTA.match?(File.basename(e.name)) }
    return primary.first if primary.one?

    refseq = refseq_twin(primary)
    return refseq if refseq

    names = candidates.map { |e| File.basename(e.name) }.sort.join(", ")
    raise Rejected, "The ZIP archive holds more than one genome FASTA (#{names}). " \
                    "Upload an archive with a single assembly."
  end

  # The GCF_ entry when `primary` is exactly one assembly's GenBank and RefSeq
  # copies — names identical but for the GCA_/GCF_ prefix — otherwise nil.
  def refseq_twin(primary)
    return unless primary.size == 2

    names = primary.map { |e| File.basename(e.name) }
    return unless names.map { |n| n.sub(/\AGC[AF]_/, "") }.uniq.one?

    refseq = primary.select { |e| File.basename(e.name).start_with?("GCF_") }
    genbank = primary.select { |e| File.basename(e.name).start_with?("GCA_") }
    refseq.first if refseq.one? && genbank.one?
  end

  # Stream one entry out under a hard size ceiling. The uncompressed size recorded
  # in the archive's directory is attacker-controlled, so it is not trusted — the
  # limit is enforced against the bytes actually written, and a partial file is
  # removed rather than left for the pipeline to pick up as a truncated genome.
  #
  # A second thread writes while this one inflates: zlib releases the GVL, and
  # the writes cost about as much as the inflating. On production, 1 GB took
  # 9.4 s one after the other and 5.0 s side by side.
  def extract_entry!(entry, dest, limit:, what:)
    chunks = SizedQueue.new(4)
    writer = Thread.new do
      File.open(dest, "wb") { |output| while (chunk = chunks.pop) do output.write(chunk) end }
    ensure
      chunks.close
    end
    writer.report_on_exception = false
    begin
      inflate_entry(entry, chunks, limit, what)
    rescue ClosedQueueError
      nil # the writer stopped first; joining it raises its error
    ensure
      chunks.close
    end
    writer.join
    extracted = true
  ensure
    unless extracted
      begin
        writer&.join
      rescue StandardError
        nil # the error that stopped the extraction is the one raised
      end
      FileUtils.rm_f(dest)
    end
  end

  def inflate_entry(entry, chunks, limit, what)
    written = 0
    entry.get_input_stream do |input|
      while (chunk = input.read(EXTRACT_CHUNK_BYTES))
        written += chunk.bytesize
        if written > limit
          raise Rejected, "#{what} expands beyond the #{limit / 1024**3} GB limit."
        end
        chunks.push(chunk)
      end
    end
  end

  # A genome FASTA is text whose first line, after any blank ones, starts with
  # ">". Two images uploaded under FASTA names on 7 October 2026 otherwise
  # reached the pipeline, which could only report a byte it could not decode.
  def reject_unless_fasta!(path)
    problem = fasta_problem(genome_head(path))
    raise Rejected, problem if problem
  end

  # nil when the first bytes read as a FASTA, otherwise what to tell the submitter.
  def fasta_problem(head)
    text = head.sub(/\A[ \t\r\n]+/n, "")
    return nil if text.start_with?(">")
    return "The genome file is empty." if head.empty?

    kind = NOT_FASTA.find { |magic, _| text.start_with?(magic) }&.last
    looks_like = kind ? "This file looks like #{kind}, not a genome FASTA. " : "This file is not a genome FASTA. "
    "#{looks_like}A FASTA file is text whose first line starts with “>”, such as “>chr1”."
  end

  # The first bytes of the genome as the pipeline will read them, decompressed.
  def genome_head(path)
    data = if path.to_s.end_with?(".gz")
      Zlib::GzipReader.open(path.to_s) { |gz| gz.read(64) }
    else
      File.binread(path, 64)
    end
    data.to_s.b
  rescue Zlib::Error
    raise Rejected, "The gzip file could not be read. Check that the download finished and try again."
  end
end
