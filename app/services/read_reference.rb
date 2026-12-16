# Reference bases for the read view (docs/VARIANT_PIPELINE.md, "The read view"),
# in the build the reviewer's reads are aligned to. The browser needs them to
# decode a CRAM, which stores each read as differences from the reference, and
# to find the mismatches in a BAM that carries no MD tags.
#
# GRCh38 comes from the human genome's own FASTA. GRCh37 comes from the two
# FASTAs GRCh37 liftover already keeps (docs/DEPLOYMENT.md, "GRCh37 liftover"):
# 1000 Genomes' for files naming contigs 1 and MT, UCSC's hg19 for chr1 and
# chrM, chosen by how the reads name the contig, because hg19's chrM is a
# different sequence from GRCh37's MT.
#
# Bases are upper-cased: hg19 is soft-masked, and a CRAM decoder reads the
# reference base as one of ACGTN.
class ReadReference
  BUILDS = %w[GRCh38 GRCh37].freeze
  # One request's bases. A CRAM asks for a slice's span at once, and a slice of
  # 10,000 short reads at low coverage spans a few hundred kilobases.
  MAX_SPAN = 2_000_000

  class Unavailable < StandardError; end

  class << self
    # The contig's length, as the reads' build has it, or Unavailable.
    def length(build:, contig:)
      resolve(build, contig).fetch(:length)
    end

    # 1-based, inclusive bases `start`..`stop` of `contig`, cut at its end.
    def bases(build:, contig:, start:, stop:)
      raise ArgumentError, "start and stop must be positions from 1, start first" unless start.to_i >= 1 && stop.to_i >= start.to_i
      raise ArgumentError, "at most #{MAX_SPAN.to_fs(:delimited)} bases at once" if stop - start + 1 > MAX_SPAN

      target = resolve(build, contig)
      stop = [ stop, target[:length] ].min
      raise Unavailable, "#{contig} ends at #{target[:length].to_fs(:delimited)}" if start > stop

      bases = target[:read].call(start - 1, stop - 1)
      raise Unavailable, "the #{build} reference could not be read for #{contig}" if bases.blank?

      bases.upcase
    end

    private

    def resolve(build, contig)
      raise ArgumentError, "build must be one of #{BUILDS.join(', ')}" unless BUILDS.include?(build)

      build == "GRCh38" ? grch38(contig) : grch37(contig)
    end

    def grch38(contig)
      accession = Grch38Contigs.accession_for(contig)
      chromosome = accession && Chromosome.find_by(chr_accession: accession)
      raise Unavailable, "GRCh38 has no contig #{contig} here" unless chromosome&.sequence_length

      { length: chromosome.sequence_length.to_i,
        read: ->(from, to) { ReferenceSequence.window(chromosome, from, to) } }
    end

    def grch37(contig)
      name = contig.to_s
      hg19 = name.start_with?("chr")
      path = hg19 ? hg19_fasta : b37_fasta
      name = hg19 ? name.sub(/\AchrMT\z/, "chrM") : name.sub(/\AM\z/, "MT")
      length = fai(path)[name]
      raise Unavailable, "GRCh37 has no contig #{contig} here (#{File.basename(path)})" unless length

      { length: length, read: ->(from, to) { ReferenceSequence.file_window(path, name, from, to) } }
    end

    def b37_fasta
      ENV["GRCH37_FASTA_PATH"].presence || File.join(catalog_root, "liftover", "GRCh37", "human_g1k_v37.fasta")
    end

    def hg19_fasta
      ENV["HG19_FASTA_PATH"].presence || File.join(catalog_root, "liftover", "hg19", "hg19.fa")
    end

    def catalog_root
      ENV.fetch("VARIANT_CATALOG_ROOT", "/mnt/data/euglid/derived/variant_annotations/v1")
    end

    # Contig lengths from the FASTA's samtools index, read once per file.
    def fai(path)
      @fai ||= {}
      @fai[path] ||= begin
        index = "#{path}.fai"
        raise Unavailable, "the GRCh37 reference is not on this host (#{path})" unless File.file?(index)

        File.foreach(index).to_h { |line| name, length = line.split("\t"); [ name, length.to_i ] }
      end
    end
  end
end
