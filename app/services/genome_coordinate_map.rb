# Contig lengths and the running offsets that turn (contig, pos) into one
# genome-absolute coordinate.
#
# CGView draws a single circle or line for the whole genome, so every variant has
# to arrive as one number. The client already knows how to undo this — CoordMapper
# binary-searches the same offsets back to (contig, pos) — but the offsets
# themselves have to come from somewhere authoritative, and "somewhere" is the
# `chromosomes` table, which carries `sequence_length` per assembly.
#
# Ordered by the assembly's own contig order rather than alphabetically, because
# chr10 sorting before chr2 would draw the genome in the wrong order and nothing
# downstream would notice: every position would still map back consistently.
class GenomeCoordinateMap
  Contig = Struct.new(:label, :accession, :length, :abs_start, keyword_init: true)

  def self.for(assembly_accession)
    @cache ||= {}
    @cache[assembly_accession] ||= new(assembly_accession)
  end

  # Test seam: the memo above is process-wide and would outlive a spec that
  # changes the chromosomes table.
  def self.reset!
    @cache = {}
  end

  attr_reader :assembly_accession, :contigs

  def initialize(assembly_accession)
    @assembly_accession = assembly_accession
    @contigs = build_contigs
  end

  def genome_length
    return 0 if contigs.empty?

    last = contigs.last
    last.abs_start + last.length - 1
  end

  def absolute(accession, pos)
    contig = index[accession]
    return nil unless contig

    contig.abs_start + pos.to_i - 1
  end

  def present? = contigs.any?

  # The shape VariantController's CoordMapper reads. Labels key `contig_abs_start`
  # because that is what the client asks for by name; accessions travel alongside
  # so a caller holding either identifier can resolve the other.
  def manifest_fragment
    {
      genome_accession: assembly_accession,
      genome_abs_length: genome_length,
      contigs: contigs.map { |c| { name: c.label, length: c.length } },
      contig_abs_start: contigs.to_h { |c| [ c.label, c.abs_start ] },
      contig_accessions: contigs.to_h { |c| [ c.label, c.accession ] }
    }
  end

  private

  def index
    @index ||= contigs.index_by(&:accession)
  end

  # Assembly order, which for GRCh38 is 1..22 then X, Y, M — not the string order
  # of either the label or the accession.
  def build_contigs
    lengths = Chromosome.where(genome_accession: assembly_accession)
                        .pluck(:chr_accession, :sequence_length).to_h
    offset = 1
    ordered_accessions.filter_map do |accession|
      length = lengths[accession]
      next unless length

      contig = Contig.new(label: Grch38Contigs::ACCESSION_TO_LABEL[accession] || accession,
                          accession: accession, length: length, abs_start: offset)
      offset += length
      contig
    end
  end

  def ordered_accessions
    Grch38Contigs::LABEL_TO_ACCESSION.values
  end
end
