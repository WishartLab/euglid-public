require "open3"

# Reads reference nucleotide sequence for a chromosome, preferring the genome's
# on-disk bgzip'd FASTA (random-access `samtools faidx`, a direct block seek) and
# falling back to the legacy `chromosomes.sequence` column for genomes not yet
# migrated by `rake reference_fasta:export`.
#
# This dual path is what lets the ~266 GB `chromosomes.sequence` column be dropped
# without changing any endpoint's behaviour: callers switch to file reads as
# genomes are exported, and keep working through — and after — the column drop.
# See lib/tasks/reference_fasta.rake and the drop-column migration.
#
# `SAMTOOLS_BIN` overrides the samtools path (e.g. the bioservice conda env).
class ReferenceSequence
  class << self
    # A 0-based, inclusive [from..to] window — the same semantics every caller
    # used when slicing the DB column (`sequence[from..to]`). Returns "" for an
    # empty/back-to-front range or a nil chromosome.
    def window(chromosome, from, to, fasta_path: nil)
      return "" if chromosome.nil? || to < from

      path = fasta_path.presence || chromosome.genome&.reference_fasta_path
      if usable?(path)
        faidx(path, chromosome.chr_accession, from, to).to_s
      else
        legacy_column(chromosome)[from..to].to_s
      end
    end

    # The whole contig sequence, no newlines.
    def contig(chromosome, fasta_path: nil)
      return "" if chromosome.nil?

      path = fasta_path.presence || chromosome.genome&.reference_fasta_path
      if usable?(path)
        faidx(path, chromosome.chr_accession, nil, nil).to_s
      else
        legacy_column(chromosome)
      end
    end

    # A 0-based, inclusive [from..to] window of contig `name` in the FASTA at
    # `path`, for a reference that is not a genome in the database (the GRCh37
    # FASTAs the read view serves). Nil when samtools cannot read it.
    def file_window(path, name, from, to)
      return nil if to < from || !usable?(path)

      faidx(path, name, from, to)
    end

    private

    def usable?(path)
      path.present? && File.exist?(path)
    end

    # Safe even after the column is dropped: `respond_to?` is false once the
    # attribute no longer exists, so this returns "" instead of raising.
    def legacy_column(chromosome)
      chromosome.respond_to?(:sequence) ? chromosome.sequence.to_s : ""
    end

    # samtools uses 1-based, fully-closed regions; shift the 0-based inclusive
    # window by one on each end to return the identical bases. A nil range means
    # the whole contig.
    def faidx(path, chrom, from, to)
      region = from && to ? "#{chrom}:#{[ from, 0 ].max + 1}-#{to + 1}" : chrom
      out, _err, status = Open3.capture3(samtools_bin, "faidx", path, region)
      return nil unless status.success?

      # Drop the ">chrom[:from-to]" header line; concatenate the wrapped bases.
      out.each_line.drop(1).map(&:chomp).join
    rescue StandardError => e
      Rails.logger.warn("[ReferenceSequence] faidx failed for #{chrom}: #{e.message}")
      nil
    end

    def samtools_bin
      ENV["SAMTOOLS_BIN"].presence || "samtools"
    end
  end
end
