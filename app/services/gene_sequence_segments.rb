# Splits a transcript's genomic span into alternating exon and intron segments,
# each with its genomic coordinates and (optionally) its sequence.
#
# COORDINATES: `Transcript#exons` are 1-based inclusive, straight from GFF3.
# `ReferenceSequence.window` takes 0-based inclusive bounds (it emits
# `chrom:(from+1)-(to+1)` for samtools faidx), so the genomic window for a
# transcript at 1-based `start..stop` is `window(chrom, start - 1, stop - 1)`.
# Verified against real data: for every multi-exon yeast transcript checked,
# concatenating the exon slices out of that window — reverse-complemented for
# minus-strand genes — reproduces the stored spliced `genes.nucleotide_sequence`
# byte for byte.
#
# ORIENTATION: segments are returned in transcription order (5' -> 3'), so exon 1
# is the transcript's first exon. For a minus-strand gene that means the segment
# order is reversed relative to the coordinates and each sequence is
# reverse-complemented. The genomic coordinates on each segment are always
# forward-strand, as GFF3 gives them.
class GeneSequenceSegments
  # Introns are shown as their two ends with the middle elided. That is where the
  # biology is — the GT donor and AG acceptor sit at the boundaries — and it is
  # what removes the size cliff: a 280 kb gene like human TTN is ~97% intron, so
  # eliding the interiors makes every gene displayable instead of refusing the
  # large ones. Exons are never elided.
  DEFAULT_INTRON_FLANK = 40

  # An intron is only worth eliding if doing so actually saves something.
  MIN_ELISION_SAVING = 20

  # A safety net for the single faidx read of the gene's span, not a display
  # limit: with intron elision the payload is bounded by exonic sequence, and
  # the largest human gene's exons total ~109 kb.
  DEFAULT_MAX_SEQUENCE_SPAN = 2_000_000

  COMPLEMENT = { "A" => "T", "C" => "G", "G" => "C", "T" => "A", "N" => "N",
                 "a" => "t", "c" => "g", "g" => "c", "t" => "a", "n" => "n" }.freeze

  def self.reverse_complement(seq)
    seq.to_s.reverse.chars.map { |c| COMPLEMENT.fetch(c, c) }.join
  end

  def initialize(transcript, chromosome: nil, fasta_path: nil,
                 max_sequence_span: DEFAULT_MAX_SEQUENCE_SPAN,
                 intron_flank: DEFAULT_INTRON_FLANK)
    @transcript = transcript
    @chromosome = chromosome
    @fasta_path = fasta_path
    @max_sequence_span = max_sequence_span
    @intron_flank = intron_flank
  end

  def call
    exons = Array(@transcript.exons).map { |(a, b)| [ a.to_i, b.to_i ] }.sort_by(&:first)
    return empty_result if exons.empty?

    span_start = exons.first.first
    span_stop  = exons.last.last
    span       = span_stop - span_start + 1
    minus      = @transcript.orientation == "minus"

    # Boundaries are always available; the sequence is not.
    with_sequence = span <= @max_sequence_span
    genomic = with_sequence ? fetch_genomic(span_start, span_stop) : nil
    with_sequence = false if genomic.blank?

    segments = build_segments(exons, span_start, genomic)
    segments = segments.reverse.map { |s| flip(s) } if minus
    renumber!(segments)

    {
      contig: @transcript.chromosome_accession,
      start: span_start,
      stop: span_stop,
      span: span,
      orientation: @transcript.orientation,
      transcript_accession: @transcript.transcript_accession,
      exon_count: exons.size,
      intron_count: [ exons.size - 1, 0 ].max,
      spliced_length: @transcript.spliced_length,
      # False when the span was too large or the reference FASTA is unavailable:
      # the caller still gets every boundary, just without bases.
      has_sequence: with_sequence,
      max_sequence_span: @max_sequence_span,
      intron_flank: @intron_flank,
      segments: segments
    }
  end

  private

  def empty_result
    {
      contig: @transcript.chromosome_accession, start: nil, stop: nil, span: 0,
      orientation: @transcript.orientation,
      transcript_accession: @transcript.transcript_accession,
      exon_count: 0, intron_count: 0, spliced_length: 0,
      has_sequence: false, max_sequence_span: @max_sequence_span,
      intron_flank: @intron_flank, segments: []
    }
  end

  def fetch_genomic(span_start, span_stop)
    return nil if @chromosome.nil?

    ReferenceSequence.window(@chromosome, span_start - 1, span_stop - 1, fasta_path: @fasta_path)
  end

  # Exons interleaved with the gaps between them, in ascending coordinate order.
  def build_segments(exons, span_start, genomic)
    segments = []
    exons.each_with_index do |(estart, estop), i|
      segments << segment("exon", estart, estop, span_start, genomic)
      next_start = exons[i + 1]&.first
      # Abutting exons have no intron between them, so emit none.
      segments << segment("intron", estop + 1, next_start - 1, span_start, genomic) if next_start && next_start > estop + 1
    end
    segments
  end

  def segment(kind, from, to, span_start, genomic)
    seq = genomic ? genomic[(from - span_start)..(to - span_start)] : nil
    length = to - from + 1
    base = { kind: kind, start: from, stop: to, length: length, sequence: seq, elided: 0 }
    return base unless kind == "intron" && seq

    elide(base, seq)
  end

  # Keep the intron's two ends and drop the middle, reporting how much was
  # dropped so the caller can render the gap honestly rather than implying the
  # bases are contiguous.
  def elide(segment, seq)
    keep = @intron_flank
    return segment if keep <= 0 || seq.length <= (keep * 2) + MIN_ELISION_SAVING

    segment.merge(
      sequence: seq[0, keep],
      sequence_tail: seq[-keep, keep],
      elided: seq.length - (keep * 2)
    )
  end

  # Reverse-complementing an elided intron also swaps its head and tail: the
  # last 40 bases of the forward strand become the first 40 read 3'->5'.
  def flip(seg)
    head = seg[:sequence]
    tail = seg[:sequence_tail]
    flipped = seg.merge(sequence: head && self.class.reverse_complement(head))
    return flipped unless tail

    flipped.merge(
      sequence: self.class.reverse_complement(tail),
      sequence_tail: self.class.reverse_complement(head)
    )
  end

  # Number exons and introns 1..n in transcription order, after any reversal.
  def renumber!(segments)
    counts = Hash.new(0)
    segments.each do |seg|
      counts[seg[:kind]] += 1
      seg[:index] = counts[seg[:kind]]
    end
    segments
  end
end
