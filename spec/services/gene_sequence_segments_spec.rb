require "rails_helper"

RSpec.describe GeneSequenceSegments do
  let(:genome) { create(:genome) }
  let(:chromosome) { create(:chromosome, genome: genome, chr_accession: "NC_TEST.1") }

  # A 60 bp contig whose every base is identifiable by position, so a slice can
  # be checked against the coordinates it claims.
  let(:contig_seq) { (1..60).map { |i| "ACGT"[(i - 1) % 4] }.join }

  # Exons 11..20 and 41..50, so the intron is 21..40.
  let(:exons) { [ [ 11, 20 ], [ 41, 50 ] ] }

  def transcript(**overrides)
    build(:transcript, genome: genome, chromosome_accession: "NC_TEST.1",
                       exons: exons, exon_count: exons.size,
                       start: exons.first.first, stop: exons.last.last, **overrides)
  end

  before do
    # window() takes 0-based inclusive bounds; return the matching slice.
    allow(ReferenceSequence).to receive(:window) do |_chrom, from, to, **_opts|
      contig_seq[from..to]
    end
  end

  def segments_for(tx)
    described_class.new(tx, chromosome: chromosome).call
  end

  it "alternates exon and intron segments across the span" do
    result = segments_for(transcript)
    expect(result[:segments].map { |s| s[:kind] }).to eq(%w[exon intron exon])
    expect(result[:exon_count]).to eq(2)
    expect(result[:intron_count]).to eq(1)
  end

  it "derives intron boundaries from the gaps between exons" do
    intron = segments_for(transcript)[:segments].find { |s| s[:kind] == "intron" }
    expect(intron[:start]).to eq(21)
    expect(intron[:stop]).to eq(40)
    expect(intron[:length]).to eq(20)
  end

  # The whole point of the coordinate care: a segment's bases must be the ones
  # at the coordinates it reports.
  it "slices each segment's sequence at its own genomic coordinates" do
    result = segments_for(transcript)
    result[:segments].each do |seg|
      expect(seg[:sequence]).to eq(contig_seq[(seg[:start] - 1)..(seg[:stop] - 1)]),
                                "#{seg[:kind]} #{seg[:index]} sequence did not match its coordinates"
    end
  end

  it "requests the genomic window with 0-based bounds" do
    segments_for(transcript)
    expect(ReferenceSequence).to have_received(:window).with(chromosome, 10, 49, any_args)
  end

  it "concatenated exons reproduce the spliced transcript" do
    result = segments_for(transcript)
    spliced = result[:segments].select { |s| s[:kind] == "exon" }.map { |s| s[:sequence] }.join
    expect(spliced).to eq(contig_seq[10..19] + contig_seq[40..49])
    expect(spliced.length).to eq(20)
  end

  describe "minus strand" do
    let(:tx) { transcript(orientation: "minus") }

    it "returns segments in transcription order, so exon 1 is the last one on the forward strand" do
      result = segments_for(tx)
      first_exon = result[:segments].find { |s| s[:kind] == "exon" }
      expect(first_exon[:index]).to eq(1)
      expect(first_exon[:start]).to eq(41)
    end

    it "reverse-complements each segment while keeping forward-strand coordinates" do
      first_exon = segments_for(tx)[:segments].find { |s| s[:kind] == "exon" }
      expected = described_class.reverse_complement(contig_seq[40..49])
      expect(first_exon[:sequence]).to eq(expected)
    end

    it "concatenated exons equal the reverse complement of the forward-strand splice" do
      result = segments_for(tx)
      spliced = result[:segments].select { |s| s[:kind] == "exon" }.map { |s| s[:sequence] }.join
      forward = contig_seq[10..19] + contig_seq[40..49]
      expect(spliced).to eq(described_class.reverse_complement(forward))
    end
  end

  it "emits no intron between abutting exons" do
    tx = transcript(exons: [ [ 11, 20 ], [ 21, 30 ] ], exon_count: 2, start: 11, stop: 30)
    expect(segments_for(tx)[:segments].map { |s| s[:kind] }).to eq(%w[exon exon])
    expect(segments_for(tx)[:intron_count]).to eq(1) # counted from exon count
  end

  it "handles a single-exon transcript" do
    tx = transcript(exons: [ [ 11, 20 ] ], exon_count: 1, start: 11, stop: 20)
    result = segments_for(tx)
    expect(result[:segments].map { |s| s[:kind] }).to eq(%w[exon])
    expect(result[:intron_count]).to eq(0)
  end

  describe "intron elision" do
    # A long intron so there is a middle to drop: exons 1..10 and 191..200.
    let(:long_seq) { (1..200).map { |i| "ACGT"[(i - 1) % 4] }.join }
    let(:long_exons) { [ [ 1, 10 ], [ 191, 200 ] ] }

    def long_transcript(**overrides)
      build(:transcript, genome: genome, chromosome_accession: "NC_TEST.1",
                         exons: long_exons, exon_count: 2, start: 1, stop: 200, **overrides)
    end

    before do
      allow(ReferenceSequence).to receive(:window) { |_c, from, to, **_o| long_seq[from..to] }
    end

    it "keeps both intron ends and reports how much was dropped" do
      result = described_class.new(long_transcript, chromosome: chromosome, intron_flank: 10).call
      intron = result[:segments].find { |s| s[:kind] == "intron" }

      expect(intron[:length]).to eq(180)          # 11..190
      expect(intron[:sequence]).to eq(long_seq[10, 10])       # first 10 of the intron
      expect(intron[:sequence_tail]).to eq(long_seq[180, 10]) # last 10 of the intron
      expect(intron[:elided]).to eq(160)
    end

    # Exons are where the sequence is read, so they are never cut.
    it "never elides an exon" do
      result = described_class.new(long_transcript, chromosome: chromosome, intron_flank: 2).call
      result[:segments].select { |s| s[:kind] == "exon" }.each do |exon|
        expect(exon[:elided]).to eq(0)
        expect(exon[:sequence].length).to eq(exon[:length])
      end
    end

    it "leaves a short intron whole rather than eliding for no saving" do
      tx = build(:transcript, genome: genome, chromosome_accession: "NC_TEST.1",
                              exons: [ [ 1, 10 ], [ 31, 40 ] ], exon_count: 2, start: 1, stop: 40)
      intron = described_class.new(tx, chromosome: chromosome, intron_flank: 10).call[:segments]
                              .find { |s| s[:kind] == "intron" }

      expect(intron[:elided]).to eq(0)
      expect(intron[:sequence_tail]).to be_nil
      expect(intron[:sequence].length).to eq(intron[:length])
    end

    # On the reverse strand the forward-strand tail is what you read first.
    it "swaps head and tail when reverse-complementing an elided intron" do
      forward = described_class.new(long_transcript, chromosome: chromosome, intron_flank: 10).call
      reverse = described_class.new(long_transcript(orientation: "minus"), chromosome: chromosome,
                                    intron_flank: 10).call

      f = forward[:segments].find { |s| s[:kind] == "intron" }
      r = reverse[:segments].find { |s| s[:kind] == "intron" }

      expect(r[:sequence]).to eq(described_class.reverse_complement(f[:sequence_tail]))
      expect(r[:sequence_tail]).to eq(described_class.reverse_complement(f[:sequence]))
      expect(r[:elided]).to eq(f[:elided])
    end

    # This is what removes the size cliff: the payload tracks exon content, not
    # the genomic span, so a mostly-intronic gene stays displayable.
    it "keeps the payload bounded by exon content for a mostly-intronic gene" do
      result = described_class.new(long_transcript, chromosome: chromosome, intron_flank: 10).call
      bases = result[:segments].sum { |s| s[:sequence].to_s.length + s[:sequence_tail].to_s.length }

      expect(result[:has_sequence]).to be(true)
      expect(bases).to be < result[:span]
    end
  end

  it "returns boundaries without bases when the span exceeds the safety cap" do
    tx = transcript(exons: [ [ 1, 10 ], [ 90_000, 90_010 ] ], exon_count: 2, start: 1, stop: 90_010)
    result = described_class.new(tx, chromosome: chromosome, max_sequence_span: 60_000).call

    expect(result[:has_sequence]).to be(false)
    expect(result[:segments].map { |s| s[:kind] }).to eq(%w[exon intron exon])
    expect(result[:segments].map { |s| s[:sequence] }).to all(be_nil)
    expect(result[:segments].last[:start]).to eq(90_000)
  end

  it "returns boundaries without bases when the reference FASTA is unavailable" do
    allow(ReferenceSequence).to receive(:window).and_return("")
    result = segments_for(transcript)

    expect(result[:has_sequence]).to be(false)
    expect(result[:segments].size).to eq(3)
  end

  it "handles a transcript with no exons at all" do
    tx = transcript(exons: [], exon_count: 0)
    result = segments_for(tx)
    expect(result[:segments]).to eq([])
    expect(result[:has_sequence]).to be(false)
  end
end
