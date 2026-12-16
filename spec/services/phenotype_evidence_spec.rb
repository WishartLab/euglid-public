require "rails_helper"

# What the two suggesters do with a phenotype, now that one can be recorded
# (F9/E3).
#
# ACMG PP4 and ClinGen CNV section 5 are the same question asked of two kinds of
# variant — does this gene explain what the patient has — and until F9/E3 neither
# could be asked at all. PP4 sat in UNCOMPUTABLE and 5A/5B sat in HUMAN_SECTIONS,
# both naming the missing patient phenotype as the reason.
#
# The three states are the whole point of these examples. Nobody recorded a
# phenotype, the phenotype was checked and did not overlap, and it overlapped —
# and the middle one must never be reported as the first.
RSpec.describe "Phenotype evidence" do
  def snv(**overrides)
    {
      "typeseq" => "exonic", "effect" => "nonsynonymous SNV", "gene_symbol" => "STXBP1",
      "gnomad_exome_all" => nil, "gnomad_genome_all" => nil
    }.merge(overrides.transform_keys(&:to_s))
  end

  # What PhenotypeMatchRunAnnotator writes for a gene that matched.
  def matched(genes: 3, direct: true, names: [ "Epileptic spasms" ])
    { "terms" => %w[HP:0011097], "names" => names, "direct" => direct,
      "min_genes_per_term" => genes, "matched_count" => 1 }
  end

  describe "ACMG PP4" do
    it "does not fire, and says nobody recorded a phenotype, when the key is absent" do
      assessment = AcmgEvidence.assess(snv)

      expect(assessment.codes).not_to include("PP4")
      expect(assessment.not_evaluated["PP4"]).to include("no phenotype recorded")
    end

    # The distinction the three-state contract exists for. A gene checked against
    # a real phenotype and found not to explain it is a *finding*, and reporting
    # it with the same sentence as "nobody asked" would erase that.
    it "distinguishes a phenotype that was checked and did not overlap" do
      assessment = AcmgEvidence.assess(snv("phenotype_match" => nil))

      expect(assessment.codes).not_to include("PP4")
      expect(assessment.not_evaluated["PP4"]).to include("does not overlap")
      expect(assessment.not_evaluated["PP4"]).not_to include("no phenotype recorded")
    end

    it "fires on a specific match, quoting the terms and the spread" do
      assessment = AcmgEvidence.assess(snv("phenotype_match" => matched(genes: 3)))

      pp4 = assessment.criteria.find { |c| c.code == "PP4" }
      expect(pp4).not_to be_nil
      expect(pp4.strength).to eq(:supporting)
      expect(pp4.why).to include("Epileptic spasms")
      expect(pp4.why).to include("3 gene(s)")
    end

    # Overlap is not specificity, and ACMG asks for specificity. Every patient
    # with a seizure disorder overlaps HP:0001250, which HPO annotates to
    # thousands of genes; PP4 firing on all of them is noise with a criterion's
    # name on it.
    it "withholds on a term too general to be specific, and says how general" do
      assessment = AcmgEvidence.assess(snv("phenotype_match" => matched(genes: 900)))

      expect(assessment.codes).not_to include("PP4")
      expect(assessment.not_evaluated["PP4"]).to include("too general")
      expect(assessment.not_evaluated["PP4"]).to include("900 genes")
    end

    # Not a rounding difference. PM2 is supporting per ClinGen SVI, so a truncating
    # variant in a haploinsufficient gene sits at 8 + 1 = 9 points, likely
    # pathogenic. PP4 is the tenth point, and the same variant becomes pathogenic.
    it "changes the classification, because one point is what the scale was short of" do
      truncating = {
        "typeseq" => "exonic", "effect" => "stopgain", "gene_symbol" => "STXBP1",
        "gnomad_exome_all" => nil, "gnomad_genome_all" => nil,
        "gene_evidence" => { "clingen_dosage" => {
          "classifications" => [ "Sufficient evidence for haploinsufficiency" ]
        } }
      }

      without = AcmgEvidence.assess(truncating.merge("phenotype_match" => nil))
      with = AcmgEvidence.assess(truncating.merge("phenotype_match" => matched))

      expect(without.all_codes).to contain_exactly("PVS1", "PM2")
      expect(without.classification).to eq(:likely_pathogenic)   # 8 + 1

      expect(with.all_codes).to contain_exactly("PVS1", "PM2", "PP4")
      expect(with.classification).to eq(:pathogenic)
    end
  end

  # Since 2026-11-16 Exomiser's own PP4 call decides where Exomiser classified the
  # variant (AcmgEvidence.exomiser_pp4); the in-house match is the fallback.
  describe "Exomiser's PP4 call" do
    def exomiser(evidence:, classification: "LIKELY_PATHOGENIC")
      { "exomiser_rank" => 1, "exomiser_gene" => "STXBP1", "exomiser_phenotype_score" => 0.9746,
        "exomiser_acmg_classification" => classification, "exomiser_acmg_evidence" => evidence,
        "exomiser_disease" => { "id" => "ORPHA:1934", "name" => "Early infantile epileptic encephalopathy" } }
    end

    it "fires PP4 at the strength Exomiser assigned, saying it was Exomiser's" do
      assessment = AcmgEvidence.assess(snv(**exomiser(evidence: %w[PS2 PP4_Moderate]),
                                           "phenotype_match" => matched(genes: 3)))

      pp4 = assessment.criteria.find { |c| c.code == "PP4" }
      expect(pp4.strength).to eq(:moderate)
      expect(pp4.why).to include("Exomiser assigned PP4_Moderate", "0.975", "Early infantile epileptic encephalopathy")
      expect(AcmgEvidence.exomiser_pp4(exomiser(evidence: %w[PP4])).first).to eq(:supporting)
      expect(AcmgEvidence.exomiser_pp4(exomiser(evidence: %w[PP4_Strong])).first).to eq(:strong)
    end

    # Exomiser's answer stands where it gave one, even against the in-house match.
    it "withholds PP4 where Exomiser classified the variant without it" do
      assessment = AcmgEvidence.assess(snv(**exomiser(evidence: %w[PM2_Supporting], classification: "UNCERTAIN_SIGNIFICANCE"),
                                           "phenotype_match" => matched(genes: 3)))

      expect(assessment.codes).not_to include("PP4")
      expect(assessment.not_evaluated["PP4"]).to include("Exomiser classified this variant without PP4")
    end

    it "falls back to the in-house match for a variant Exomiser did not rank or classify" do
      unranked = AcmgEvidence.assess(snv("exomiser_rank" => nil, "phenotype_match" => matched(genes: 3)))
      unclassified = AcmgEvidence.assess(snv(**exomiser(evidence: [], classification: nil),
                                             "phenotype_match" => matched(genes: 3)))

      [ unranked, unclassified ].each do |assessment|
        expect(assessment.criteria.find { |c| c.code == "PP4" }.why).to include("Epileptic spasms")
      end
    end

    describe "in ClinGen CNV section 5" do
      def cnv(**overrides)
        { "cnv_kind" => ClingenCnvScore::LOSS, "cnv_gene_count" => 1,
          "cnv_population_frequency" => nil, "cnv_clingen_dosage_regions" => [] }
          .merge(overrides.transform_keys(&:to_s))
      end

      def de_novo(payload) = ClingenCnvScore.assess(cnv(**payload), inheritance: "de_novo")
                                            .sections.find { |s| s.code == "5A" }

      it "reads Exomiser's grade onto section 4's de novo scale: strong 4A, moderate 4B, supporting 4C" do
        expect(de_novo(exomiser(evidence: %w[PP4_Strong])).weight).to eq("4A")
        expect(de_novo(exomiser(evidence: %w[PP4_Moderate])).weight).to eq("4B")
        expect(de_novo(exomiser(evidence: %w[PP4_Supporting])).weight).to eq("4C")
        expect(de_novo(exomiser(evidence: %w[PP4_Moderate])).points).to eq(0.30)
        # Classified without PP4: nobody weighed the phenotype, so the floor.
        floor = de_novo(exomiser(evidence: %w[PM2], classification: "UNCERTAIN_SIGNIFICANCE")
                        .merge("phenotype_match" => matched(genes: 3)))
        expect([ floor.weight, floor.points ]).to eq([ nil, 0.15 ])
      end

      it "counts section 5 as weighed once Exomiser has graded the phenotype" do
        score = ClingenCnvScore.assess(cnv(**exomiser(evidence: %w[PP4_Supporting])), inheritance: "de_novo")

        expect(score.not_evaluated.keys).not_to include("5")
        expect(score.sections.find { |s| s.code == "5A" }.why).to include("Exomiser assigned PP4_Supporting")
      end

      it "falls back to the in-house match where Exomiser made no call" do
        expect(de_novo("exomiser_rank" => nil, "phenotype_match" => matched(genes: 3)).weight).to eq("4B")
      end
    end
  end

  describe "ClinGen CNV section 5" do
    def cnv(**overrides)
      { "cnv_kind" => ClingenCnvScore::LOSS, "cnv_gene_count" => 1,
        "cnv_population_frequency" => nil, "cnv_clingen_dosage_regions" => [] }
        .merge(overrides.transform_keys(&:to_s))
    end

    def section(score, code) = score.sections.find { |s| s.code == code }

    # The floor, and it stays the floor. "Nobody said" must never score higher
    # than "checked and it fits".
    it "scores 5A at the 4C weight with no phenotype, and keeps section 5 reserved for a human" do
      score = ClingenCnvScore.assess(cnv, inheritance: "de_novo")

      expect(section(score, "5A").points).to eq(0.15)
      expect(section(score, "5A").weight).to be_nil
      expect(score.not_evaluated.keys).to include("5")
    end

    # 4D: the phenotype was recorded and points away from these genes, which the
    # standard scores at zero, not at the floor an unrecorded phenotype gets.
    it "weighs 5A as 4D when the phenotype was checked and did not overlap" do
      score = ClingenCnvScore.assess(cnv("phenotype_match" => nil), inheritance: "de_novo")

      expect(section(score, "5A").points).to eq(0.0)
      expect(section(score, "5A").weight).to eq("4D")
      expect(section(score, "5A").why).to include("overlaps nothing")
      expect(score.not_evaluated.keys).not_to include("5")
    end

    it "weighs a consistent but general phenotype as 4C" do
      score = ClingenCnvScore.assess(cnv("phenotype_match" => matched(genes: 900)),
                                     inheritance: "de_novo")

      expect(section(score, "5A").points).to eq(0.15)
      expect(section(score, "5A").weight).to eq("4C")
      # No longer outstanding — it has been weighed, and leaving it listed would
      # tell the reader the score is missing points it has already counted.
      expect(score.not_evaluated.keys).not_to include("5")
    end

    # 4A needs a phenotype "relatively unique" to the gene; a term shared by up to
    # fifty genes is specific but not unique, so the in-house match tops out at 4B.
    it "weighs a specific one as 4B" do
      score = ClingenCnvScore.assess(cnv("phenotype_match" => matched(genes: 3)),
                                     inheritance: "de_novo")

      expect(section(score, "5A").points).to eq(0.30)
      expect(section(score, "5A").weight).to eq("4B")
      expect(section(score, "5A").why).to include("highly specific")
    end

    # The same ceiling as PP4, deliberately: both are asking how many things could
    # cause this presentation, about the same matched terms.
    it "splits 4B from 4C at the ceiling PP4 uses" do
      expect(ClingenCnvScore::SPECIFIC_GENES_PER_TERM)
        .to eq(AcmgEvidence::DEFAULTS.fetch(:pp4_max_genes_per_term))
    end

    # Inherited from an unaffected parent, the patient's phenotype decides
    # between 5B and 5C; with nobody saying whether the parent is affected, 5F.
    it "weighs an inherited call by the transmitting parent and the phenotype" do
      specific = cnv("phenotype_match" => matched(genes: 3))

      expect(section(ClingenCnvScore.assess(specific, inheritance: "maternal", parents: { "mother" => false }),
                     "5B").points).to eq(-0.30)
      expect(section(ClingenCnvScore.assess(cnv("phenotype_match" => matched(genes: 900)), inheritance: "maternal",
                                            parents: { "mother" => false }), "5C").points).to eq(-0.15)
      expect(section(ClingenCnvScore.assess(specific, inheritance: "inherited"), "5F").points).to eq(0.0)
    end
  end
end
