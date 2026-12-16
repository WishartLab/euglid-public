# One transcript from an assembly's NCBI GFF3, with its exon/intron structure.
#
# `exons`, `cds`, `utr5` and `utr3` are arrays of `[start, stop]` pairs in
# 1-based inclusive genomic coordinates, ascending and non-overlapping — the
# shape CGView's `Feature.locations` consumes directly.
#
# NOTE: `gene_id` is the FK to `genes.id`. The NCBI integer gene identifier is
# `ncbi_gene_id` (the `genes` table stores that same value in a column *also*
# called `gene_id`, which is why this table renames it).
class Transcript < ApplicationRecord
  belongs_to :genome
  belongs_to :gene,       optional: true
  belongs_to :chromosome, optional: true

  scope :representative, -> { where(is_representative: true) }
  scope :coding,         -> { where(gene_biotype: "protein_coding") }
  scope :spliced,        -> { where("exon_count > 1") }

  # Transcripts overlapping a window on one contig. Half-open in neither
  # direction: GFF3 coordinates are inclusive, so a transcript touching either
  # edge of the window is included.
  scope :overlapping, ->(contig, start_bp, stop_bp) {
    where(chromosome_accession: contig)
      .where("transcripts.start <= :stop AND transcripts.stop >= :start",
             start: start_bp, stop: stop_bp)
  }

  # Introns are the gaps between consecutive exons. Derived rather than stored
  # so there is one source of truth for the structure.
  def introns
    (exons || []).each_cons(2).filter_map do |(_, prev_stop), (next_start, _)|
      [ prev_stop + 1, next_start - 1 ] if next_start > prev_stop + 1
    end
  end

  def intron_count
    introns.size
  end

  def spliced_length
    (exons || []).sum { |(a, b)| b - a + 1 }
  end

  def coding_length
    (cds || []).sum { |(a, b)| b - a + 1 }
  end

  def strand
    orientation == "minus" ? -1 : 1
  end

  # The label the viewer shows. Mirrors the precedence in
  # docs/NCBI_REFERENCE_DATA.md: Name/symbol, locus_tag, product, then
  # accession.
  def display_name
    gene_symbol.presence || locus_tag.presence || product.presence ||
      transcript_accession.presence || transcript_gff_id
  end

  # A CGView feature with `locations`, which the fork renders as exon blocks
  # joined by thin intron connectors (see cgview-js `Feature#draw`). A coding
  # transcript also sends its coding range as the fork's thick range, so the
  # UTRs either side of it draw thin.
  def to_cgview_feature
    feature = {
      type: gene_biotype == "protein_coding" ? "CDS" : (feature_type || "transcript"),
      name: display_name,
      start: start,
      stop: stop,
      locations: exons,
      strand: strand,
      source: "GENE_STRUCTURE",
      contig: chromosome_accession,
      legend: legend_name,
      meta: {
        "Gene Name" => display_name,
        "Gene Symbol" => gene_symbol,
        "Gene ID" => ncbi_gene_id,
        "Locus Tag" => locus_tag,
        "Transcript" => transcript_accession,
        "Protein Accession" => protein_accession,
        "Transcript Type" => feature_type,
        "Gene Type" => gene_biotype,
        "Product" => product,
        "Exons" => exon_count,
        "Introns" => intron_count,
        "Spliced Length" => spliced_length,
        "Coding Length" => coding_length,
        "Representative" => is_representative
      }.compact
    }
    if (range = coding_range)
      feature[:thickStart], feature[:thickStop] = range
    end
    feature
  end

  # [first, last] coding base, ascending on either strand; nil for a transcript
  # with no CDS. The stored columns, else the CDS pairs they were taken from.
  def coding_range
    pairs = Array(cds).select { |pair| pair.is_a?(Array) && pair.size == 2 && pair.all?(Integer) }
    return nil if pairs.empty?

    [ coding_start || pairs.map(&:first).min, coding_stop || pairs.map(&:last).max ]
  end

  # Legend buckets mirror the map's own legend so the exon track reads as the
  # same map and takes its colours: protein-coding by strand, in NCBI's + and −
  # (bioservice/services/cgview_gene_features.py), with pseudogenes and
  # non-coding transcripts called out separately.
  def legend_name
    return "Pseudogene" if pseudo
    return feature_type.presence || "Non-coding" unless gene_biotype == "protein_coding"

    orientation == "minus" ? "Protein-coding (− strand)" : "Protein-coding (+ strand)"
  end
end
