require "rails_helper"

# The ClinGen CNV standard (Riggs et al. 2020) is a points worksheet with separate
# rubrics for loss and gain. Almost every way of getting it wrong produces a
# plausible number rather than an error, so what these test is the arithmetic and,
# more than that, the direction — a rubric applied to the wrong direction inverts
# the conclusion without complaining.
#
# What is deliberately *not* tested for a score is section 4 and the
# partial-overlap branches, because they are deliberately not scored. Those get
# tests that they stay at zero and stay named.
RSpec.describe ClingenCnvScore do
  def score(payload, inheritance: nil)
    described_class.assess({ "cnv_kind" => "loss" }.merge(payload), inheritance: inheritance)
  end

  def points(payload, inheritance: nil) = score(payload, inheritance: inheritance).total
  def codes(payload, inheritance: nil) = score(payload, inheritance: inheritance).codes

  def hi_region(name, relation:, rating: "Sufficient Evidence for Haploinsufficiency")
    { "id" => "ISCA-1", "name" => name, "relation" => relation,
      "haploinsufficiency" => rating, "triplosensitivity" => "No Evidence for Triplosensitivity" }
  end

  def ts_region(name, relation:, rating: "Sufficient Evidence for Triplosensitivity")
    { "id" => "ISCA-2", "name" => name, "relation" => relation,
      "haploinsufficiency" => "No Evidence for Haploinsufficiency", "triplosensitivity" => rating }
  end

  # --- what this is even asked about -------------------------------------------

  it "says nothing about a variant that is not a copy-number call" do
    # nil, not a zero score. An SNV scored 0 and classified "uncertain" would be
    # indistinguishable from a CNV the standard genuinely places there.
    expect(described_class.assess({ "gene_symbol" => "SCN1A" })).to be_nil
    expect(described_class.assess({})).to be_nil
  end

  # Section 2E/2I hands these to the sequence-variant framework, and AcmgEvidence
  # assesses them; scoring them here as well would give one call two answers.
  it "leaves a call with both ends inside one gene to ACMG/AMP" do
    intragenic = { "cnv_gene_count" => 1, "cnv_genes" => [ { "symbol" => "NKX2-3", "relation" => "contained_by" } ] }

    expect(score(intragenic)).to be_nil
    expect(described_class.assess({ "cnv_kind" => "gain" }.merge(intragenic))).to be_nil
    expect(score(intragenic.merge("cnv_genes" => [ { "symbol" => "NKX2-3", "relation" => "partial" } ]))).not_to be_nil
  end

  it "scores an unspecified <CNV> as a loss, which is the branch that flags rather than dismisses" do
    # Loss reaches the gene-count bands sooner and is the direction
    # haploinsufficiency applies to, so reading an unstated direction as a loss
    # errs towards review.
    assessment = described_class.assess({ "cnv_kind" => "both", "cnv_gene_count" => 30 })

    expect(assessment.kind).to eq("loss")
    expect(assessment.codes).to include("3B")
  end

  # --- section 1 ----------------------------------------------------------------

  describe "section 1 — is there anything in it" do
    it "penalises an interval with no RefSeq gene of any kind" do
      expect(points({ "cnv_gene_count" => 0, "cnv_noncoding_gene_count" => 0 })).to eq(-0.60)
      expect(codes({ "cnv_gene_count" => 0 })).to include("1B")
    end

    # "Other known functionally important elements" is broader than genes, and a
    # non-coding RNA is one. Scoring 1B over it would call a microRNA deletion an
    # empty stretch of genome.
    it "does not penalise one covering only a non-coding gene" do
      assessment = score({ "cnv_gene_count" => 0, "cnv_noncoding_gene_count" => 2 })

      expect(assessment.codes).to include("1A")
      expect(assessment.total).to eq(0.0)
    end

    it "says what it actually looked at, since it cannot see regulatory elements" do
      why = score({ "cnv_gene_count" => 0 }).sections.first.why

      expect(why).to match(/RefSeq/).and match(/regulatory elements were not checked/)
    end
  end

  # --- section 2 ----------------------------------------------------------------

  describe "section 2 — established dosage-sensitive regions" do
    it "awards the full point for wholly containing an established HI region" do
      assessment = score({ "cnv_gene_count" => 1,
                         "cnv_clingen_dosage_regions" => [ hi_region("HI-GENE", relation: "contains") ] })

      expect(assessment.codes).to include("2A")
      expect(assessment.total).to eq(1.00)
      expect(assessment.classification).to eq(:pathogenic)
    end

    # The polarity that inverts a conclusion. A duplication of a haploinsufficient
    # gene is not the finding haploinsufficiency describes.
    it "does not award it to a duplication of that same haploinsufficient region" do
      assessment = described_class.assess(
        { "cnv_kind" => "gain", "cnv_gene_count" => 1,
        "cnv_clingen_dosage_regions" => [ hi_region("HI-GENE", relation: "contains") ] })

      expect(assessment.codes).not_to include("2A")
      expect(assessment.total).to eq(0.0)
    end

    it "awards it to a duplication of an established triplosensitive region" do
      assessment = described_class.assess(
        { "cnv_kind" => "gain", "cnv_gene_count" => 1,
        "cnv_clingen_dosage_regions" => [ ts_region("TS-GENE", relation: "contains") ] })

      expect(assessment.codes).to include("2A")
      expect(assessment.total).to eq(1.00)
    end

    # "Sufficient evidence" is the bar. Anything below it is explicitly not
    # established, and firing 2A on a gene somebody once suspected is how an
    # automated scorer manufactures pathogenic calls.
    %w[
      Little\ Evidence\ for\ Haploinsufficiency
      Emerging\ Evidence\ for\ Haploinsufficiency
      No\ Evidence\ for\ Haploinsufficiency
      Gene\ Associated\ with\ Autosomal\ Recessive\ Phenotype
    ].each do |rating|
      it "does not award it on a rating of #{rating.inspect}" do
        assessment = score({ "cnv_gene_count" => 1,
                           "cnv_clingen_dosage_regions" => [
                             hi_region("MAYBE", relation: "contains", rating: rating)
                           ] })

        expect(assessment.codes).not_to include("2A")
      end
    end

    it "records a partial overlap at zero rather than dropping it" do
      # An established dosage-sensitive gene is under this CNV. It earns no points
      # because deciding which of 2C-2E applies is a human's job, and saying so is
      # more useful than silence.
      assessment = score({ "cnv_gene_count" => 1,
                         "cnv_clingen_dosage_regions" => [ hi_region("HI-GENE", relation: "partial") ] })

      expect(assessment.codes).to include("2B")
      expect(assessment.sections.find { |s| s.code == "2B" }.points).to eq(0.0)
      expect(assessment.total).to eq(0.0)
    end
  end

  describe "section 2 — established benign regions" do
    it "subtracts the full point for a common curated benign region" do
      assessment = score({ "cnv_gene_count" => 1, "cnv_benign_gold_standard" => true,
                         "cnv_population_frequency" => 0.15 })

      expect(assessment.codes).to include("2F")
      expect(assessment.total).to eq(-1.00)
      expect(assessment.classification).to eq(:benign)
    end

    it "uses the gain rubric's code for a duplication" do
      assessment = described_class.assess(
        { "cnv_kind" => "gain", "cnv_gene_count" => 1,
        "cnv_benign_gold_standard" => true, "cnv_population_frequency" => 0.15 })

      expect(assessment.codes).to include("2C")
      expect(assessment.total).to eq(-1.00)
    end

    # The standard is explicit that a database hit is not an established benign
    # region. DGV holds one-off calls from single studies, and treating presence
    # as establishment would score -1.00 on every CNV in a common repeat.
    it "does not subtract it for a rare gold-standard match" do
      assessment = score({ "cnv_gene_count" => 1, "cnv_benign_gold_standard" => true,
                         "cnv_population_frequency" => 0.0001 })

      expect(assessment.codes).not_to include("2F")
      expect(assessment.total).to eq(0.0)
    end

    it "does not subtract it for a common CNV with no curated benign region" do
      assessment = score({ "cnv_gene_count" => 1, "cnv_population_frequency" => 0.15 })

      expect(assessment.codes).not_to include("2F")
    end

    it "requires a number, not merely a frequency key" do
      assessment = score({ "cnv_gene_count" => 1, "cnv_benign_gold_standard" => true,
                         "cnv_population_frequency" => nil })

      expect(assessment.codes).not_to include("2F")
    end
  end

  # --- section 3 ----------------------------------------------------------------

  describe "section 3 — gene count, which is not the same question for both directions" do
    # A duplication has to be substantially bigger than a deletion before gene
    # count alone says anything. Using one set of bands for both over-scores every
    # large duplication.
    [
      [ "loss", 24, 0.0,  "3A" ], [ "loss", 25, 0.45, "3B" ], [ "loss", 34, 0.45, "3B" ],
      [ "loss", 35, 0.90, "3C" ],
      [ "gain", 34, 0.0,  "3A" ], [ "gain", 35, 0.45, "3B" ], [ "gain", 49, 0.45, "3B" ],
      [ "gain", 50, 0.90, "3C" ]
    ].each do |kind, genes, expected, code|
      it "scores a #{kind} of #{genes} genes at #{expected} (#{code})" do
        assessment = described_class.assess({ "cnv_kind" => kind, "cnv_gene_count" => genes })

        expect(assessment.codes).to include(code)
        expect(assessment.total).to eq(expected)
      end
    end

    it "is absent, not zero, when the gene overlap was never computed" do
      # Scoring 3A here would assert "fewer than 25 genes" on a CNV nobody counted.
      assessment = described_class.assess({ "cnv_kind" => "loss" })

      expect(assessment.codes).not_to include("3A", "3B", "3C")
    end
  end

  # --- section 5 ----------------------------------------------------------------

  describe "section 5 — inheritance" do
    def section5(payload = { "cnv_gene_count" => 1 }, inheritance:, parents: {})
      described_class.assess({ "cnv_kind" => "loss" }.merge(payload), inheritance: inheritance, parents: parents)
                     .sections.find { |s| s.code.start_with?("5") }
    end

    # 5A weighs a de novo call on section 4's de novo scale by the patient's
    # phenotype. Nothing here has one, so the 4C weight is the floor: claiming 4A
    # or 4B would be inventing the judgement the standard asks for.
    it "scores a confirmed de novo as 5A at the 4C weight, the floor" do
      assessment = score({ "cnv_gene_count" => 1 }, inheritance: RunVariant::DE_NOVO)

      expect(assessment.codes).to include("5A")
      expect(assessment.total).to eq(0.15)
      expect(assessment.sections.find { |s| s.code == "5A" }.why).to match(/floor/)
    end

    it "scores an unconfirmed de novo as assumed: 5A at 0.10" do
      expect(section5(inheritance: RunVariant::DE_NOVO_UNCONFIRMED))
        .to have_attributes(code: "5A", points: 0.10)
    end

    # The codes the standard gives these rows. Until 2 December 2026 the de novo
    # weights were emitted as 5A/5B/5C/5D, which in the standard are a de novo, two
    # negative inherited-from-unaffected rows and segregation.
    it "lowers a call inherited from an apparently unaffected parent (5B/5C)" do
      expect(section5(inheritance: RunVariant::MATERNAL, parents: { "mother" => false }))
        .to have_attributes(code: "5C", points: -0.15)
      expect(section5({ "cnv_gene_count" => 1, "phenotype_match" => { "terms" => %w[HP:1], "min_genes_per_term" => 2 } },
                      inheritance: RunVariant::PATERNAL, parents: { "father" => false }))
        .to have_attributes(code: "5B", points: -0.30, weight: "4B")
    end

    it "scores segregation with an affected parent as 5D at zero: one meiosis is below 4F's three" do
      expect(section5(inheritance: RunVariant::MATERNAL, parents: { "mother" => true }))
        .to have_attributes(code: "5D", points: 0.0)
    end

    it "records 5F when the transmitting parent's status was not given" do
      found = section5(inheritance: RunVariant::MATERNAL, parents: { "mother" => nil })

      expect(found).to have_attributes(code: "5F", points: 0.0)
      expect(found.why).to include("affected status was not given")
    end

    it "does not lower an X-linked or recessive call for an unaffected carrier parent" do
      [ RunVariant::X_LINKED, RunVariant::HOM_RECESSIVE ].each do |label|
        expect(section5(inheritance: label, parents: { "mother" => false, "father" => false }))
          .to have_attributes(code: "5F", points: 0.0)
      end
    end

    it "reads a duo's tested parent for an inheritance from it" do
      expect(section5(inheritance: RunVariant::FROM_TESTED_PARENT, parents: { "father" => false }))
        .to have_attributes(code: "5C", points: -0.15)
    end

    it "weighs nothing when the family check found a declared parent is not the proband's" do
      found = described_class.assess({ "cnv_kind" => "loss", "cnv_gene_count" => 1 }, inheritance: RunVariant::DE_NOVO,
                                     family_problem: "the declared father is not related to the proband")
                             .sections.find { |s| s.code.start_with?("5") }

      expect(found).to have_attributes(code: "5F", points: 0.0)
      expect(found.why).to include("family check found that the declared father is not related")
    end

    it "records 5F, at zero, when inheritance was never derived" do
      expect(section5(inheritance: nil)).to have_attributes(code: "5F", points: 0.0)
    end
  end

  # --- section 4 ------------------------------------------------------------------

  describe "section 4 — evidence, never a score" do
    let(:payload) do
      { "cnv_gene_count" => 1, "cnv_clinvar_matches" => 247,
        "cnv_clinvar_significance" => "Pathogenic", "cnv_clinvar_imprecise" => false,
        "cnv_clinvar_records" => Array.new(9) { |i| { "id" => "nssv#{i}" } },
        "cnv_clingen_recurrent_regions" => [ "22q11.2 recurrent (DGS) region" ] }
    end

    # 247 pathogenic laboratory classifications is the strongest case evidence this
    # pipeline can assemble, and it is still not section 4: that section is
    # weighted by whether a reported patient's phenotype matches this one, and a
    # classification is not a phenotype.
    it "adds no points however much of it there is" do
      assessment = score(payload)

      expect(assessment.total).to eq(0.0)
      expect(assessment.classification).to eq(:uncertain_significance)
    end

    it "assembles it for the human who has to weigh it" do
      evidence = score(payload).evidence

      expect(evidence["clinvar_sv_matches"]).to eq(247)
      expect(evidence["clinvar_sv_significance"]).to eq("Pathogenic")
      expect(evidence["recurrent_regions"]).to eq([ "22q11.2 recurrent (DGS) region" ])
    end

    it "bounds the record list it carries into the payload" do
      expect(score(payload).evidence["clinvar_sv_records"].size).to eq(5)
    end

    it "carries no evidence block when there is no case evidence" do
      expect(score({ "cnv_gene_count" => 1 }).evidence).to be_nil
    end

    # The section-4 candidates: ClinVar's pathogenic CNVs in affected individuals
    # sharing a gene with the call, on plain overlap (structural source, `_cases`).
    # Same size or smaller supports pathogenicity if the phenotype matches; larger
    # is not informative. The phenotype half is a curator's, so nothing is scored.
    describe "the affected-individual CNVs that overlap these genes" do
      let(:overlaps) do
        { "cnv_gene_count" => 3, "cnv_clinvar_case_overlap_count" => 4,
          "cnv_clinvar_case_within_count" => 2,
          "cnv_clinvar_case_overlaps" => Array.new(7) { |i| { "id" => "nssv#{i}", "relation" => "within_call" } } }
      end

      it "counts them, and the same-size-or-smaller ones, for the curator" do
        candidates = score(overlaps).evidence["section_4_candidates"]

        expect(candidates).to include("count" => 4, "same_size_or_smaller" => 2)
        expect(candidates["summary"]).to start_with(
          "4 pathogenic or likely pathogenic ClinVar CNVs in affected individuals overlap " \
          "these genes, 2 of them the same size or smaller"
        )
      end

      it "awards nothing for them, however many there are" do
        assessment = score(overlaps.merge("cnv_clinvar_case_overlap_count" => 40,
                                          "cnv_clinvar_case_within_count" => 40))

        expect(assessment.total).to eq(0.0)
        expect(assessment.codes).not_to include("4")
        expect(assessment.not_evaluated.keys).to include("4")
      end

      it "bounds the records it carries; the structural field keeps the rest" do
        expect(score(overlaps).evidence["section_4_candidates"]["records"].size).to eq(5)
      end

      it "says so when the structural source looked and found none" do
        candidates = score({ "cnv_gene_count" => 2, "cnv_clinvar_case_overlap_count" => 0,
                             "cnv_clinvar_case_within_count" => 0 }).evidence["section_4_candidates"]

        expect(candidates["count"]).to eq(0)
        expect(candidates["summary"]).to start_with("no pathogenic or likely pathogenic ClinVar CNV")
      end

      it "does not invent a zero for an annotation from before the source looked" do
        expect(score({ "cnv_gene_count" => 2 }).evidence).to be_nil
      end

      it "sits beside the reciprocal-overlap evidence rather than replacing it" do
        evidence = score(payload.merge(overlaps)).evidence

        expect(evidence["clinvar_sv_matches"]).to eq(247)
        expect(evidence["section_4_candidates"]["count"]).to eq(4)
      end

      it "reaches the payload under cnv_case_evidence" do
        written = score(overlaps).to_payload

        expect(written.dig("cnv_case_evidence", "section_4_candidates", "same_size_or_smaller")).to eq(2)
      end
    end
  end

  # --- the boundary of the automation ----------------------------------------------

  describe "what it refuses to decide" do
    it "names section 4 and the partial-overlap branches, with the points they could carry" do
      not_evaluated = score({ "cnv_gene_count" => 1 }).not_evaluated

      expect(not_evaluated.keys).to include("4")
      expect(not_evaluated["4"]).to match(/phenotype/)
      expect(not_evaluated.keys).to include("2C-2E", "5")
    end

    it "names the gain rubric's branches for a gain" do
      not_evaluated = described_class.assess({ "cnv_kind" => "gain", "cnv_gene_count" => 1 })
                                     .not_evaluated

      expect(not_evaluated.keys).to include("2I")
    end
  end

  # --- classification --------------------------------------------------------------

  describe "the bands" do
    [
      [ 1.00, :pathogenic ], [ 0.99, :pathogenic ],
      [ 0.98, :likely_pathogenic ], [ 0.90, :likely_pathogenic ],
      [ 0.89, :uncertain_significance ], [ 0.0, :uncertain_significance ],
      [ -0.89, :uncertain_significance ],
      [ -0.90, :likely_benign ], [ -0.98, :likely_benign ],
      [ -0.99, :benign ], [ -1.50, :benign ]
    ].each do |total, expected|
      it "places #{total} in #{expected}" do
        expect(described_class.classify(total)).to eq(expected)
      end
    end
  end

  describe "the payload it writes" do
    it "carries the total, the class, and every section's reason" do
      payload = score({ "cnv_gene_count" => 40,
                        "cnv_clingen_dosage_regions" => [ hi_region("HI", relation: "contains") ] },
                      inheritance: RunVariant::DE_NOVO).to_payload

      expect(payload["cnv_score"]).to eq(2.05)   # 2A 1.00 + 3C 0.90 + 5A 0.15
      expect(payload["cnv_classification"]).to eq("pathogenic")
      expect(payload["cnv_score_sections"].keys).to contain_exactly("1A", "2A", "3C", "5A")
      expect(payload["cnv_score_sections"]["2A"]["why"]).to be_present
    end

    # A reviewer reading a payload has to be able to tell "section 4 found nothing"
    # from "section 4 was never machine-scored". The second is always true here.
    it "always carries what it refused to decide" do
      expect(score({ "cnv_gene_count" => 1 }).to_payload["cnv_score_not_evaluated"]).to be_present
    end
  end
end
