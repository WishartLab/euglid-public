require "rails_helper"

# ClinGen's points scale, and the notation a curator writes codes in.
#
# This class exists because the same arithmetic now answers two questions — what
# the suggester's codes combine to, and what a reviewer's confirmed codes combine
# to. The failure it is here to prevent is silent: two implementations that agree
# on the easy cases and diverge on PVS1_Moderate, with both numbers looking
# perfectly reasonable on screen.
RSpec.describe AcmgCombiner do
  describe "parsing a code" do
    it "reads the strength from the code's own letter" do
      expect(described_class.parse("PVS1").strength).to eq(:very_strong)
      expect(described_class.parse("PS3").strength).to eq(:strong)
      expect(described_class.parse("PM2").strength).to eq(:moderate)
      expect(described_class.parse("PP3").strength).to eq(:supporting)
      expect(described_class.parse("BS1").strength).to eq(:strong)
      expect(described_class.parse("BP7").strength).to eq(:supporting)
    end

    it "reads ClinGen modifier notation, which is the point of accepting it" do
      downgraded = described_class.parse("PVS1_Moderate")

      expect(downgraded.code).to eq("PVS1")
      expect(downgraded.strength).to eq(:moderate)
      expect(downgraded).to be_modified
      expect(downgraded).to be_pathogenic
    end

    it "carries BA1 as very strong, the strength the stand-alone rule reads" do
      expect(described_class.parse("BA1").strength).to eq(:very_strong)
      expect(described_class.parse("BA1")).to be_benign
    end

    it "is case insensitive on the code but not inventive about it" do
      expect(described_class.parse("pm2").code).to eq("PM2")
      expect(described_class.parse("PM9")).to be_nil
      expect(described_class.parse("")).to be_nil
      expect(described_class.parse("PM2_Enormous")).to be_nil
    end
  end

  # Tavtigian et al. 2020: very strong 8, strong 4, moderate 2, supporting 1,
  # benign negative; >= 10 pathogenic, 6-9 likely pathogenic, 0-5 uncertain,
  # -1 to -6 likely benign, <= -7 benign.
  describe "the points scale" do
    def classify(*codes) = described_class.from_codes(codes).classification
    def points(*codes) = described_class.from_codes(codes).points

    it "combines to pathogenic at 10 points or more" do
      expect(classify("PVS1", "PM2")).to eq(:pathogenic)                       # 8 + 2
      expect(classify("PS1", "PS2", "PM2_Supporting", "PP3")).to eq(:pathogenic) # 4 + 4 + 1 + 1
      expect(points("PS1", "PM1", "PM2", "PM4")).to eq(10)
    end

    it "combines to likely pathogenic at 6 to 9" do
      expect(classify("PVS1", "PM2_Supporting")).to eq(:likely_pathogenic)     # 9
      expect(classify("PS1", "PM2")).to eq(:likely_pathogenic)                 # 6
      expect(classify("PS2", "PP3_Strong", "PM2_Supporting")).to eq(:likely_pathogenic)
    end

    it "counts the assigned strength, not the letter" do
      # The case that makes modifier notation worth supporting at all: the same
      # codes reach different classes on the strength a curator assigned.
      expect(classify("PVS1", "PM2_Supporting")).to eq(:likely_pathogenic)   # 9
      expect(classify("PVS1_Moderate", "PM2_Supporting")).to eq(:uncertain_significance) # 3
      expect(classify("BP4_Moderate", "PM2_Supporting")).to eq(:likely_benign) # -1
    end

    it "combines to likely benign at -1 to -6 and benign at -7 or less" do
      expect(classify("BA1")).to eq(:benign)
      expect(classify("BS1", "BS2")).to eq(:benign)        # -8
      expect(classify("BS1", "BP4")).to eq(:likely_benign) # -5
      expect(classify("BP4")).to eq(:likely_benign)        # -1
      expect(classify("BP4_Strong", "BS2")).to eq(:benign)
    end

    it "sums evidence pointing both ways" do
      expect(classify("PVS1", "BS1")).to eq(:uncertain_significance)  # 8 - 4
      expect(points("PS2", "PM2_Supporting", "BP4_Moderate")).to eq(3)
    end

    # BA1 is stand-alone and not summed; against pathogenic evidence that reaches
    # likely pathogenic on its own, the conflict is the finding.
    it "reports uncertain when BA1 meets likely-pathogenic evidence" do
      expect(classify("PVS1", "PS1", "BA1")).to eq(:uncertain_significance)
      expect(classify("PM2_Supporting", "BA1")).to eq(:benign)
    end

    it "reports uncertain for no criteria at all" do
      expect(classify).to eq(:uncertain_significance)
      expect(points).to eq(0)
    end
  end

  describe "codes it does not recognise" do
    it "returns them rather than dropping them" do
      result = described_class.from_codes(%w[PM2 PXX9 BP7])

      expect(result.unrecognized).to eq(%w[PXX9])
      expect(result.recognized.map(&:code)).to eq(%w[PM2 BP7])
    end
  end

  describe "the vocabulary handed to the reviewer's panel" do
    it "names a token for every strength of every code" do
      vocabulary = described_class.vocabulary

      expect(vocabulary.keys).to match_array(described_class::CODES)
      expect(vocabulary["PM2"]["default"]).to eq("moderate")
      expect(vocabulary["PM2"]["tokens"]["moderate"]).to eq("PM2")
      expect(vocabulary["PM2"]["tokens"]["supporting"]).to eq("PM2_Supporting")
      expect(vocabulary["BP7"]["direction"]).to eq("benign")
    end

    # The panel builds its request out of these strings. If one of them did not
    # round-trip, a reviewer would check a box, see the criterion listed, and
    # have it rejected at the boundary as a typo.
    it "round-trips every token it advertises" do
      described_class.vocabulary.each do |code, entry|
        entry["tokens"].each do |strength, token|
          parsed = described_class.parse(token)
          expect(parsed).not_to be_nil, "#{token} did not parse"
          expect(parsed.code).to eq(code)
          expect(parsed.strength.to_s).to eq(strength)
        end
      end
    end
  end

  describe "the suggester and the reviewer agreeing" do
    # AcmgEvidence delegates here. This is the assertion that keeps it that way:
    # a payload the suggester classifies must reach the same class when its codes
    # are handed back as strings, which is the path the reviewer's panel takes.
    it "gives the same answer for the same codes by either route" do
      assessment = AcmgEvidence.assess({
        "typeseq" => "exonic", "effect" => "stopgain", "gene_symbol" => "SCN2A",
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil,
        "gnomad_constraint_pli" => 0.99, "clingen_haploinsufficiency" => 3
      })
      tokens = assessment.criteria.map do |criterion|
        AcmgCombiner.vocabulary.dig(criterion.code, "tokens", criterion.strength.to_s)
      end

      expect(tokens).to all(be_present)
      expect(described_class.from_codes(tokens).classification).to eq(assessment.classification)
    end
  end
end
