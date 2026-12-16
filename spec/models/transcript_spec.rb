require "rails_helper"

RSpec.describe Transcript do
  describe "#introns" do
    it "derives the gaps between consecutive exons" do
      tx = build(:transcript, exons: [ [ 100, 200 ], [ 301, 400 ], [ 500, 600 ] ])
      expect(tx.introns).to eq([ [ 201, 300 ], [ 401, 499 ] ])
      expect(tx.intron_count).to eq(2)
    end

    it "is empty for a single-exon transcript" do
      tx = build(:transcript, :single_exon)
      expect(tx.introns).to eq([])
      expect(tx.intron_count).to eq(0)
    end

    # Abutting exons happen in NCBI annotation; there is no intron between them
    # and emitting a zero/negative-length range would break the connector draw.
    it "skips zero-length gaps between abutting exons" do
      tx = build(:transcript, exons: [ [ 100, 200 ], [ 201, 300 ] ])
      expect(tx.introns).to eq([])
    end
  end

  describe "lengths" do
    it "sums exon and CDS spans inclusively" do
      tx = build(:transcript, exons: [ [ 1, 10 ], [ 21, 30 ] ], cds: [ [ 5, 10 ], [ 21, 25 ] ])
      expect(tx.spliced_length).to eq(20)
      expect(tx.coding_length).to eq(11)
    end
  end

  describe "#legend_name" do
    it "files coding transcripts under the map's protein-coding entry for their strand" do
      expect(build(:transcript).legend_name).to eq("Protein-coding (+ strand)")
      expect(build(:transcript, :minus_strand).legend_name).to eq("Protein-coding (− strand)")
    end

    it "labels non-coding transcripts by feature type" do
      expect(build(:transcript, :non_coding).legend_name).to eq("tRNA")
    end

    it "labels pseudogenes regardless of strand" do
      expect(build(:transcript, pseudo: true, orientation: "minus").legend_name).to eq("Pseudogene")
    end
  end

  describe "#display_name" do
    it "prefers the gene symbol, then locus tag, product, then accession" do
      expect(build(:transcript, gene_symbol: "SNC1").display_name).to eq("SNC1")
      expect(build(:transcript, gene_symbol: nil, locus_tag: "YAL030W").display_name).to eq("YAL030W")
      expect(build(:transcript, gene_symbol: nil, locus_tag: nil, product: "myosin 4").display_name)
        .to eq("myosin 4")
      expect(
        build(:transcript, gene_symbol: nil, locus_tag: nil, product: nil,
                           transcript_accession: "NM_1.1").display_name
      ).to eq("NM_1.1")
    end
  end

  describe "#to_cgview_feature" do
    it "emits exon ranges as `locations`, which is what the fork draws spliced" do
      tx = build(:transcript)
      feature = tx.to_cgview_feature

      expect(feature[:locations]).to eq([ [ 87286, 87387 ], [ 87501, 87752 ] ])
      expect(feature[:start]).to eq(87286)
      expect(feature[:stop]).to eq(87752)
      expect(feature[:strand]).to eq(1)
      expect(feature[:contig]).to eq("NC_001133.9")
      expect(feature[:source]).to eq("GENE_STRUCTURE")
      expect(feature[:meta]["Exons"]).to eq(2)
      expect(feature[:meta]["Introns"]).to eq(1)
    end

    it "reports strand -1 for minus-strand transcripts" do
      expect(build(:transcript, :minus_strand).to_cgview_feature[:strand]).to eq(-1)
    end

    it "drops nil metadata rather than shipping empty rows to the gene card" do
      feature = build(:transcript, protein_accession: nil, product: nil).to_cgview_feature
      expect(feature[:meta]).not_to have_key("Protein Accession")
      expect(feature[:meta]).not_to have_key("Product")
    end

    # The fork draws everything outside the thick range thin: the UTRs.
    it "sends a coding transcript's coding range as the thick range" do
      tx = build(:transcript, cds: [ [ 87_300, 87_387 ], [ 87_501, 87_700 ] ], coding_start: 87_300, coding_stop: 87_700)
      expect(tx.to_cgview_feature).to include(thickStart: 87_300, thickStop: 87_700)
    end

    it "falls back to the CDS pairs when the coding columns are empty" do
      tx = build(:transcript, cds: [ [ 87_501, 87_700 ], [ 87_300, 87_387 ] ], coding_start: nil, coding_stop: nil)
      expect(tx.to_cgview_feature).to include(thickStart: 87_300, thickStop: 87_700)
    end

    it "sends no thick range for a non-coding transcript, which draws whole" do
      feature = build(:transcript, gene_biotype: "lncRNA", cds: [], coding_start: nil, coding_stop: nil).to_cgview_feature
      expect(feature).not_to have_key(:thickStart)
      expect(feature).not_to have_key(:thickStop)
    end
  end

  describe ".overlapping" do
    let(:genome) { create(:genome) }

    before do
      create(:transcript, genome: genome, chromosome_accession: "NC_1", start: 100,  stop: 200)
      create(:transcript, genome: genome, chromosome_accession: "NC_1", start: 5000, stop: 6000)
      create(:transcript, genome: genome, chromosome_accession: "NC_2", start: 100,  stop: 200)
    end

    it "returns transcripts overlapping the window on that contig only" do
      expect(genome.transcripts.overlapping("NC_1", 150, 300).count).to eq(1)
      expect(genome.transcripts.overlapping("NC_1", 1, 10_000).count).to eq(2)
      expect(genome.transcripts.overlapping("NC_2", 150, 300).count).to eq(1)
    end

    # GFF3 coordinates are inclusive, so a transcript touching either edge of
    # the window is inside it.
    it "includes transcripts that only touch the window edges" do
      expect(genome.transcripts.overlapping("NC_1", 200, 250).count).to eq(1)
      expect(genome.transcripts.overlapping("NC_1", 50, 100).count).to eq(1)
    end

    it "excludes transcripts entirely outside the window" do
      expect(genome.transcripts.overlapping("NC_1", 201, 4999).count).to eq(0)
    end
  end
end
