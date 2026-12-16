require "rails_helper"

# The rules, one at a time. AcmgEvidence takes a hash and returns an assessment,
# so these run without a database and every case states the whole input.
#
# What is being guarded here is not that the arithmetic runs — it is that each
# criterion fires on the evidence it is supposed to and stays silent otherwise.
# The expensive failure is a criterion that fires too readily: PVS1 on a nonsense
# variant in an LOF-tolerant gene, or PM2 on an allele gnomAD was never asked
# about, both of which turn a benign variant into a reportable one.
RSpec.describe AcmgEvidence do
  # A minimal payload for a rare missense that no source has anything to say
  # about, so each example can add only the fields its rule reads.
  def payload(**overrides)
    {
      "typeseq" => "exonic",
      "effect" => "nonsynonymous SNV",
      "gene_symbol" => "SCN2A",
      "gnomad_exome_all" => nil,
      "gnomad_genome_all" => nil
    }.merge(overrides.transform_keys(&:to_s))
  end

  def assess(payload, **options) = described_class.assess(payload, **options)

  describe "PVS1" do
    it "fires at very strong for a nonsense variant in a ClinGen haploinsufficient gene" do
      assessment = assess(payload(
        "effect" => "stopgain",
        "gene_evidence" => { "clingen_dosage" => {
          "classifications" => [ "Sufficient Evidence for Haploinsufficiency / No Evidence for Triplosensitivity" ]
        } }
      ))

      pvs1 = assessment.criteria.find { |c| c.code == "PVS1" }
      expect(pvs1.strength).to eq(:very_strong)
      expect(pvs1.why).to include("ClinGen", "haploinsufficiency")
    end

    it "downgrades to moderate when only gnomAD constraint supports loss of function" do
      assessment = assess(payload("effect" => "frameshift deletion", "gnomad_constraint_pli" => 0.99))

      pvs1 = assessment.criteria.find { |c| c.code == "PVS1" }
      expect(pvs1.strength).to eq(:moderate)
      expect(pvs1.why).to include("not curated by ClinGen")
    end

    # The overcall this guards against: a truncating variant in a gene that
    # tolerates truncation is not evidence of pathogenicity.
    it "does not fire when ClinGen reports no evidence for haploinsufficiency" do
      assessment = assess(payload(
        "effect" => "stopgain",
        "gnomad_constraint_pli" => 0.1,
        "gene_evidence" => { "clingen_dosage" => {
          "classifications" => [ "No Evidence for Haploinsufficiency" ]
        } }
      ))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("no evidence for haploinsufficiency")
    end

    it "does not fire when nothing establishes the gene's mechanism" do
      assessment = assess(payload("effect" => "stopgain"))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("no dosage curation or constraint")
    end

    it "treats a canonical splice-site call as a null variant" do
      assessment = assess(payload(
        "typeseq" => "splicing", "effect" => nil,
        "distance_splice_junction" => 1, "gnomad_constraint_pli" => 0.95
      ))

      expect(assessment.codes).to include("PVS1")
    end
  end

  describe "PVS1 against gnomAD's own LoF judgement" do
    def truncating(**overrides)
      payload(
        "effect" => "stopgain",
        "gene_evidence" => { "clingen_dosage" => {
          "classifications" => [ "Sufficient Evidence for Haploinsufficiency" ]
        } },
        **overrides
      )
    end

    it "fires when LOFTEE calls the loss of function high confidence" do
      expect(assess(truncating("pext_loftee" => "HC", "pext_mean" => 0.9)).codes).to include("PVS1")
    end

    # LOFTEE is gnomAD looking at this exact predicted LoF and deciding it
    # probably is not one. Overriding that with the guideline's strongest
    # criterion is not defensible.
    it "refuses when LOFTEE calls it low confidence" do
      assessment = assess(truncating("pext_loftee" => "LC", "pext_loftee_flags" => "SINGLE_EXON"))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("low-confidence", "SINGLE_EXON")
    end

    # ClinGen's PVS1 decision tree asks whether the exon is expressed at all.
    it "refuses when the affected base is barely transcribed" do
      assessment = assess(truncating("pext_mean" => 0.02))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("2.0% of transcripts")
    end

    it "fires normally when pext says the exon is well expressed" do
      expect(assess(truncating("pext_mean" => 0.94)).codes).to include("PVS1")
    end

    # gnomAD curators manually reviewed 734 predicted LoF variants and decided 519
    # of them are not losses of function. Where such a verdict exists it is a human
    # statement about this exact allele, and it outranks both automated checks above.
    it "refuses when a curator recorded that this exact variant is not a loss of function" do
      assessment = assess(truncating(
        "pext_loftee" => "HC", "pext_mean" => 0.9,
        "gnomad_lof_curation_verdict" => "Not LoF",
        "gnomad_lof_curation_flags" => [ "Last Exon" ]
      ))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("gnomAD curators", "not lof", "Last Exon")
    end

    it "refuses on the hedged verdict too" do
      assessment = assess(truncating("gnomad_lof_curation_verdict" => "Likely not LoF"))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("likely not lof")
    end

    # "We looked and could not tell" is not a licence to assert the guideline's
    # strongest criterion.
    it "refuses when the curator could not decide" do
      assessment = assess(truncating("gnomad_lof_curation_verdict" => "Uncertain"))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("uncertain")
    end

    it "fires when the curator confirmed the loss of function" do
      expect(assess(truncating("gnomad_lof_curation_verdict" => "LoF")).codes).to include("PVS1")
      expect(assess(truncating("gnomad_lof_curation_verdict" => "Likely LoF")).codes).to include("PVS1")
    end

    # The overwhelming majority of variants have no curation row at all, and the
    # criterion must behave exactly as it did before this field existed.
    it "is unaffected when no curator has looked at the variant" do
      expect(assess(truncating).codes).to include("PVS1")
    end
  end

  describe "PM4 and BP3, which are the same fact read two ways" do
    def inframe(**overrides)
      payload("effect" => "nonframeshift deletion", "low_complexity_region" => false, **overrides)
    end

    it "assigns PM4 to an in-frame indel outside a repeat" do
      assessment = assess(inframe)

      expect(assessment.codes).to include("PM4")
      expect(assessment.benign_codes).not_to include("BP3")
    end

    it "assigns BP3 instead of PM4 inside a repeat" do
      assessment = assess(inframe(
        "low_complexity_region" => true, "in_simple_repeat" => true, "simple_repeat_period" => 3
      ))

      expect(assessment.benign_codes).to include("BP3")
      expect(assessment.codes).not_to include("PM4")
      expect(assessment.benign_criteria.find { |c| c.code == "BP3" }.why)
        .to include("period-3 tandem repeat")
    end

    it "names the repeat class when RepeatMasker supplied one" do
      assessment = assess(inframe(
        "low_complexity_region" => true, "repeat_class" => "Satellite", "repeat_name" => "TAR1"
      ))

      expect(assessment.benign_criteria.find { |c| c.code == "BP3" }.why)
        .to include("Satellite repeat", "TAR1")
    end

    # Absence of a repeat flag means "not in a repeat" only once the tracks have
    # been read. Before that it means nothing, and PM4 still applies.
    it "reports BP3 unevaluated when the repeat tracks were never queried" do
      assessment = assess(payload("effect" => "nonframeshift deletion"))

      expect(assessment.not_evaluated["BP3"]).to include("not queried")
      expect(assessment.codes).to include("PM4")
    end
  end

  # ClinGen's de novo recommendation (SVI v1.1): points by phenotype fit and
  # confirmed parentage, summed to a strength. PS2 with confirmed parentage, PM6
  # without.
  describe "PS2 and PM6" do
    def match(genes) = { "phenotype_match" => { "terms" => %w[HP:0001250], "names" => %w[Seizure],
                                                "min_genes_per_term" => genes } }
    let(:checked) { { "partners" => [], "parentage" => { "confirmed" => %w[father mother] } } }

    def de_novo(fit_payload, family: checked) = assess(payload(**fit_payload), inheritance: "de_novo", family: family)
    def found(assessment) = assessment.criteria.find { |c| %w[PS2 PM6].include?(c.code) }

    it "reads the point table: 2, 1 and 0.5 with confirmed parentage are strong, moderate, supporting" do
      expect(found(de_novo(match(3)))).to have_attributes(code: "PS2", strength: :strong)
      expect(found(de_novo(match(30)))).to have_attributes(code: "PS2", strength: :moderate)
      expect(found(de_novo(match(400)))).to have_attributes(code: "PS2", strength: :supporting)
      expect(found(de_novo(match(30))).why).to include("parental relationships confirmed by the family check", "1.0 point(s)")
    end

    # Without the family check, parentage is not confirmed: half the points, as PM6.
    it "halves the points as PM6 when parentage is not confirmed" do
      expect(found(de_novo(match(3), family: nil))).to have_attributes(code: "PM6", strength: :moderate)
      expect(found(de_novo(match(30), family: nil))).to have_attributes(code: "PM6", strength: :supporting)
      # 0.25 is below supporting.
      heterogeneous = de_novo(match(400), family: nil)
      expect(found(heterogeneous)).to be_nil
      expect(heterogeneous.not_evaluated["PM6"]).to include("0.25 point(s)", "below the 0.5")
    end

    # The public example's artefactual de novos: a phenotype that overlaps nothing
    # the gene causes earns nothing, however clean the trio.
    it "awards nothing when the phenotype is not consistent with the gene" do
      assessment = de_novo({ "phenotype_match" => nil })

      expect(found(assessment)).to be_nil
      expect(assessment.not_evaluated["PS2"]).to include("not consistent with the gene", "0.0 point(s)")
    end

    it "takes Exomiser's PP4 grade as the phenotype fit where Exomiser classified the variant" do
      exomiser = ->(grade) { { "exomiser_acmg_classification" => "LIKELY_PATHOGENIC",
                               "exomiser_acmg_evidence" => [ grade ].compact, "exomiser_phenotype_score" => 0.9 } }

      expect(found(de_novo(exomiser.call("PP4_Strong")))).to have_attributes(code: "PS2", strength: :strong)
      expect(found(de_novo(exomiser.call("PP4_Moderate")))).to have_attributes(code: "PS2", strength: :moderate)
      expect(found(de_novo(exomiser.call("PP4")))).to have_attributes(code: "PS2", strength: :supporting)
      expect(found(de_novo(exomiser.call(nil)))).to be_nil
    end

    it "drops one level in a gene known only for recessive disease, with no second variant" do
      recessive = match(3).merge("gene_evidence" => { "gencc" => { "inheritance" => [ "Autosomal recessive" ] } })

      assessment = de_novo(recessive)
      expect(found(assessment)).to have_attributes(code: "PS2", strength: :moderate)
      expect(found(assessment).why).to include("known only for recessive disease")
    end

    # A parent's no-call: the variant was not tested in both parents.
    it "awards nothing to a de novo a parent was not called at" do
      assessment = assess(payload(**match(3)), inheritance: "de_novo_unconfirmed", family: checked)

      expect(assessment.codes).not_to include("PS2", "PM6")
      expect(assessment.not_evaluated["PM6"]).to include("not tested in both parents")
    end

    # Called de novo, but the reads fail slivar's test (DenovoGateRunAnnotator):
    # the de novo occurrence is not established, whatever the phenotype.
    it "awards nothing to a de novo whose reads fail the de novo test" do
      assessment = assess(payload(**match(3)), inheritance: RunVariant::DE_NOVO_LOW_SUPPORT, family: checked)

      expect(assessment.codes).not_to include("PS2", "PM6")
      expect(assessment.not_evaluated["PS2"]).to include("fail slivar's de novo test", "allele balance")
    end

    it "records why de novo was not evaluated for an inherited variant" do
      assessment = assess(payload, inheritance: "maternal")

      expect(assessment.not_evaluated["PS2"]).to eq("inheritance is maternal, not de novo")
    end

    # PS2 and PM6 are de novo in a patient with the disease. GIAB's RTG trio, a
    # reference genome uploaded with no phenotype, had three de novo variants
    # suggested likely pathogenic on PS2, PM2 and PP3 alone.
    it "counts neither without a recorded phenotype, and says the variant is de novo" do
      confirmed = assess(payload("revel_score" => 0.95), inheritance: "de_novo", family: checked)

      expect(confirmed.codes).not_to include("PS2")
      expect(confirmed.not_evaluated["PS2"]).to include("de novo, with both parents called reference",
                                                        "no phenotype was recorded")
      expect(confirmed.classification).to eq(:uncertain_significance)
    end
  end

  describe "PM2" do
    it "fires at supporting strength when the allele is absent from gnomAD" do
      assessment = assess(payload)

      pm2 = assessment.criteria.find { |c| c.code == "PM2" }
      expect(pm2.strength).to eq(:supporting)
      expect(pm2.why).to include("absent from gnomAD")
    end

    # The failure this exists to prevent: no gnomAD keys because the source never
    # ran looks exactly like no gnomAD keys because the allele is novel.
    it "refuses to fire when gnomAD was never queried" do
      assessment = assess({ "effect" => "nonsynonymous SNV", "gene_symbol" => "SCN2A" })

      expect(assessment.codes).not_to include("PM2")
      expect(assessment.not_evaluated["PM2"]).to eq("gnomAD was not queried for this allele")
    end

    it "does not fire when gnomAD reports homozygotes" do
      assessment = assess(payload("gnomad_genome_all" => 0.00001, "gnomad_genome_nhomalt" => 2))

      expect(assessment.codes).not_to include("PM2")
      expect(assessment.not_evaluated["PM2"]).to include("2 homozygote(s)")
    end

    it "does not fire above the rarity threshold" do
      expect(assess(payload("gnomad_exome_all" => 0.002)).codes).not_to include("PM2")
    end
  end

  # One calibrated tool, chosen in advance (Pejaver et al. 2022), not a vote.
  describe "computational evidence" do
    it "reads REVEL on ClinGen's calibrated intervals, up to strong" do
      { 0.95 => :strong, 0.80 => :moderate, 0.70 => :supporting }.each do |revel, strength|
        pp3 = assess(payload("revel_score" => revel)).criteria.find { |c| c.code == "PP3" }

        expect(pp3.strength).to eq(strength)
        expect(pp3.why).to include("REVEL", "Pejaver et al. 2022")
      end
    end

    it "reads BP4 on the benign intervals, holding the very strong one at strong" do
      { 0.25 => :supporting, 0.10 => :moderate, 0.01 => :strong, 0.001 => :strong }.each do |revel, strength|
        bp4 = assess(payload("revel_score" => revel)).benign_criteria.find { |c| c.code == "BP4" }

        expect(bp4.strength).to eq(strength)
      end
      expect(assess(payload("revel_score" => 0.001)).benign_criteria.find { |c| c.code == "BP4" }.why)
        .to include("very strong in ClinGen's calibration", "held at strong")
    end

    # The indeterminate range between BP4's supporting bound and PP3's.
    it "fires neither between 0.290 and 0.644" do
      expect(assess(payload("revel_score" => 0.5)).all_codes).not_to include("PP3", "BP4")
    end

    # A vote used to let eleven correlated predictors outvote one calibrated
    # one. Only the chosen tool counts; the rest stay on the evidence panel.
    it "counts only the chosen tool, whatever the others say" do
      assessment = assess(payload("revel_score" => 0.5, "cadd_phred" => 35.0, "sift_pred" => "D",
                                  "polyphen2_hdiv_pred" => "D", "mutationtaster_pred" => "D", "gerp_rs" => 5.5))

      expect(assessment.all_codes).not_to include("PP3", "BP4")
    end

    it "fires neither when the tool has no score" do
      expect(assess(payload("cadd_phred" => 35.0)).all_codes).not_to include("PP3", "BP4")
    end

    # Calibrated on missense changes only; a nonsense change's REVEL means nothing.
    it "reads no protein predictor off a change that is not missense" do
      assessment = assess(payload("effect" => "stopgain", "revel_score" => 0.99))

      expect(assessment.all_codes).not_to include("PP3")
    end

    it "takes AlphaMissense instead when a lab chooses it" do
      choose = { missense_predictor: "alphamissense" }
      strong = assess(payload("alphamissense_score" => 0.995, "revel_score" => 0.1), thresholds: choose)

      expect(strong.criteria.find { |c| c.code == "PP3" }.strength).to eq(:strong)
      expect(strong.all_codes).not_to include("BP4")
      expect(assess(payload("alphamissense_score" => 0.98), thresholds: choose)
               .criteria.find { |c| c.code == "PP3" }.strength).to eq(:moderate)
    end

    it "holds PP3 at moderate beside PM1" do
      hot_spot = {
        "protein_position" => 123, "protein_ref" => "Arg", "protein_alt" => "Gln", "protein_features" => [],
        "clinvar_residue" => { "same_change" => [], "window" => 5, "pathogenic_in_window" => 4,
                               "benign_in_window" => 0, "other_changes" => [] }
      }
      assessment = assess(payload("revel_score" => 0.95, **hot_spot))

      expect(assessment.codes).to include("PM1")
      pp3 = assessment.criteria.find { |c| c.code == "PP3" }
      expect(pp3.strength).to eq(:moderate)
      expect(pp3.why).to include("beside PM1")
    end
  end

  describe "PP5" do
    it "fires for a pathogenic ClinVar record with review stars" do
      assessment = assess(payload(
        "clinvar_germline_classification" => "Pathogenic",
        "clinvar_review_stars" => 2, "clinvar_number_submitters" => 7
      ))

      expect(assessment.criteria.find { |c| c.code == "PP5" }.why).to include("2 review star(s)", "7 submitters")
    end

    it "does not fire for a zero-star submission" do
      assessment = assess(payload(
        "clinvar_germline_classification" => "Pathogenic", "clinvar_review_stars" => 0
      ))

      expect(assessment.codes).not_to include("PP5")
      expect(assessment.not_evaluated["PP5"]).to include("below the 1-star bar")
    end

    it "does not fire on a conflicting interpretation" do
      assessment = assess(payload(
        "clinvar_germline_classification" => "Conflicting classifications of pathogenicity",
        "clinvar_review_stars" => 2
      ))

      expect(assessment.codes).not_to include("PP5")
    end

    # What ClinvarEvidenceRunAnnotator adds. The star rating cannot express either
    # of these, and both change whether the aggregate is a reputable source.
    describe "with the submission breakdown behind the aggregate" do
      def reported(submissions)
        payload(
          "clinvar_germline_classification" => "Pathogenic", "clinvar_review_stars" => 2,
          "clinvar_number_submitters" => 5, "clinvar_submissions" => submissions
        )
      end

      it "names the contributing submissions and their methods" do
        assessment = assess(reported(
          "total" => 6, "contributing" => 5,
          "methods" => { "clinical testing" => 5 },
          "conflict" => "none"
        ))

        expect(assessment.criteria.find { |c| c.code == "PP5" }.why)
          .to include("5 contributing submission(s)", "5 clinical testing")
      end

      # A literature-only entry can carry assertion criteria and so earn a review
      # star without any laboratory having tested a patient.
      it "refuses when no contributing submission came from clinical testing" do
        assessment = assess(reported(
          "total" => 3, "contributing" => 3,
          "methods" => { "literature only" => 2, "research" => 1 },
          "conflict" => "none"
        ))

        expect(assessment.codes).not_to include("PP5")
        expect(assessment.not_evaluated["PP5"])
          .to include("no contributing submission", "literature only", "research")
      end

      it "refuses when the submissions behind a pathogenic aggregate span benign" do
        assessment = assess(reported(
          "total" => 8, "contributing" => 8,
          "methods" => { "clinical testing" => 8 },
          "classifications" => { "Pathogenic" => 6, "Benign" => 2 },
          "conflict" => "medically_significant"
        ))

        expect(assessment.codes).not_to include("PP5")
        expect(assessment.not_evaluated["PP5"]).to include("pathogenic and benign", "Benign×2")
      end

      it "still fires on a minor disagreement, which is not a clinical one" do
        assessment = assess(reported(
          "total" => 4, "contributing" => 4,
          "methods" => { "clinical testing" => 4 },
          "conflict" => "minor"
        ))

        expect(assessment.codes).to include("PP5")
      end

      # The stage is opt-in. Where it has not run the criterion must be exactly what
      # it was before — a missing stage may not silently tighten a rule.
      it "falls back to the aggregate submitter count when the stage has not run" do
        assessment = assess(payload(
          "clinvar_germline_classification" => "Pathogenic",
          "clinvar_review_stars" => 2, "clinvar_number_submitters" => 7
        ))

        expect(assessment.criteria.find { |c| c.code == "PP5" }.why).to include("7 submitters")
      end
    end
  end

  describe "benign criteria" do
    it "fires BA1 above five percent" do
      assessment = assess(payload("gnomad_genome_all" => 0.31))

      expect(assessment.benign_criteria.find { |c| c.code == "BA1" }.strength).to eq(:very_strong)
      expect(assessment.classification).to eq(:benign)
    end

    it "fires BS1 but not BA1 between one and five percent" do
      assessment = assess(payload("gnomad_genome_all" => 0.02))

      expect(assessment.benign_codes).to include("BS1")
      expect(assessment.benign_codes).not_to include("BA1")
    end

    it "fires BS2 on repeated homozygotes in gnomAD" do
      assessment = assess(payload("gnomad_genome_all" => 0.004, "gnomad_genome_nhomalt" => 12))

      expect(assessment.benign_codes).to include("BS2")
    end

    it "fires BP7 for an unconserved synonymous variant away from a splice site" do
      assessment = assess(payload("effect" => "synonymous SNV", "phylop100way" => -0.3))

      expect(assessment.benign_codes).to include("BP7")
    end

    # The cascade's third pass exists to surface synonymous variants that may
    # disrupt splicing; calling those benign here would undo it.
    it "does not fire BP7 for a conserved synonymous variant" do
      assessment = assess(payload("effect" => "synonymous SNV", "phylop100way" => 4.1))

      expect(assessment.benign_codes).not_to include("BP7")
    end

    it "does not fire BP7 next to a splice junction" do
      assessment = assess(payload(
        "effect" => "synonymous SNV", "typeseq" => "exonic;splicing",
        "distance_splice_junction" => 1, "phylop100way" => -0.3
      ))

      expect(assessment.benign_codes).not_to include("BP7")
    end
  end

  # 17% of gnomAD's rare sites are not PASS, and reading the frequency without
  # reading the flag next to it is how a site gnomAD could not genotype becomes
  # "absent from 800,000 people".
  #
  # But the flags do not all mean the same thing, and the first version of this
  # code treated them as if they did. Measured over v4.1.1 genomes, the share of
  # sites above 5% AF is 1.6% for PASS, 1.3-1.5% for AS_VQSR, 0.00% for anything
  # carrying AC0, and 99%+ for InbreedingCoeff. Only the last can manufacture a
  # frequency high enough to call a real variant benign; see
  # AcmgEvidence::FREQUENCY_INFLATING_FILTERS.
  describe "gnomAD's own verdict on the site" do
    it "refuses BA1 when the frequency could be a paralog artifact" do
      assessment = assess(payload("gnomad_genome_all" => 0.31, "gnomad_genome_filter" => "InbreedingCoeff"))

      expect(assessment.benign_codes).not_to include("BA1")
      expect(assessment.not_evaluated["BA1"]).to include("InbreedingCoeff", "excess of heterozygotes")
    end

    # The case that caught the original rule. chr22:46620567 T>TAGGGGGC is an
    # insertion in a tandem repeat: AS_VQSR because indels in repeats are hard to
    # call, and carried by 53,973 of 84,344 chromosomes with 14,219 homozygotes.
    # It is common. Withholding BA1 from it — and from ~16,000 like it on chr22
    # alone — pushes real common variants onto a reviewer's shortlist as VUS.
    it "still calls a common AS_VQSR variant benign" do
      assessment = assess(payload(
        "gnomad_genome_all" => 0.639915, "gnomad_genome_nhomalt" => 14_219,
        "gnomad_genome_filter" => "AS_VQSR"
      ))

      expect(assessment.benign_codes).to include("BA1")
      expect(assessment.classification).to eq(:benign)
    end

    it "refuses BS1 and BS2 on an inflated site" do
      assessment = assess(payload(
        "gnomad_genome_all" => 0.02, "gnomad_genome_nhomalt" => 40,
        "gnomad_genome_filter" => "InbreedingCoeff"
      ))

      expect(assessment.benign_codes).not_to include("BS1", "BS2")
    end

    it "still fires the benign criteria on a PASS site" do
      assessment = assess(payload("gnomad_genome_all" => 0.31, "gnomad_genome_filter" => "PASS"))

      expect(assessment.benign_codes).to include("BA1")
    end

    # Exomes and genomes are different capture technologies failing in different
    # places. Pooling their filters lets one dataset's failure discredit a
    # frequency it says nothing about — here, an exome flagged for het excess
    # standing in the way of a clean genome measurement.
    it "does not let one dataset's filter discredit the other's number" do
      assessment = assess(payload(
        "gnomad_exome_all" => 0.3, "gnomad_exome_filter" => "InbreedingCoeff",
        "gnomad_genome_all" => 0.31, "gnomad_genome_filter" => "PASS"
      ))

      expect(assessment.benign_codes).to include("BA1")
    end

    # The real chr22:46620567 pairing: AC0 in exomes, a solid 0.64 in genomes.
    it "reads through an exome AC0 to the genome frequency beside it" do
      assessment = assess(payload(
        "gnomad_exome_all" => 0.0, "gnomad_exome_filter" => "AC0;AS_VQSR",
        "gnomad_genome_all" => 0.639915, "gnomad_genome_nhomalt" => 14_219,
        "gnomad_genome_filter" => "AS_VQSR"
      ))

      expect(assessment.benign_codes).to include("BA1")
    end

    # The other direction, and the one a plain maximum gets wrong: the flagged
    # dataset holds the bigger number. Believing it would assert BA1 on an
    # alignment artifact; blocking on it would throw away the PASS measurement
    # sitting right next to it. Neither is the answer — the PASS number is.
    it "prefers a trustworthy low frequency over a suspect high one" do
      assessment = assess(payload(
        "gnomad_exome_all" => 0.8, "gnomad_exome_filter" => "InbreedingCoeff",
        "gnomad_genome_all" => 0.00002, "gnomad_genome_filter" => "PASS"
      ))

      expect(assessment.benign_codes).not_to include("BA1", "BS1")
      # Taking the 0.8 would suppress PM2 as well as asserting BA1, leaving a
      # genuinely rare allele with no criteria at all.
      expect(assessment.codes).to include("PM2")
      expect(assessment.criteria.find { |c| c.code == "PM2" }.why).to include("2e-05")
    end

    # But when every dataset is suspect there is nothing better to fall back to,
    # and the refusal has to be recorded rather than quietly reading the number.
    it "records a refusal when no dataset is trustworthy" do
      assessment = assess(payload(
        "gnomad_exome_all" => 0.8, "gnomad_exome_filter" => "InbreedingCoeff",
        "gnomad_genome_all" => 0.7, "gnomad_genome_filter" => "InbreedingCoeff"
      ))

      expect(assessment.benign_codes).not_to include("BA1")
      expect(assessment.not_evaluated["BA1"]).to include("InbreedingCoeff")
    end

    it "drops only the suspect dataset's homozygotes from BS2" do
      assessment = assess(payload(
        "gnomad_exome_nhomalt" => 40, "gnomad_exome_filter" => "InbreedingCoeff",
        "gnomad_genome_nhomalt" => 2, "gnomad_genome_filter" => "PASS"
      ))

      # 2 genome homozygotes on their own are under the threshold of 5, and the
      # 40 from the flagged exome dataset must not make up the difference.
      expect(assessment.benign_codes).not_to include("BS2")

      trusted = assess(payload(
        "gnomad_exome_nhomalt" => 40, "gnomad_exome_filter" => "InbreedingCoeff",
        "gnomad_genome_nhomalt" => 9, "gnomad_genome_filter" => "PASS"
      ))
      expect(trusted.benign_codes).to include("BS2")
    end

    # Rarity is still the best available read, so PM2 fires — but the reason has
    # to distinguish "never confidently genotyped" from "looked and not found".
    it "fires PM2 on an AC0 site but says what AF=0 actually means there" do
      assessment = assess(payload("gnomad_genome_all" => 0.0, "gnomad_genome_filter" => "AC0"))

      pm2 = assessment.criteria.find { |c| c.code == "PM2" }
      expect(pm2).to be_present
      expect(pm2.why).to include("AC0", "never confidently genotyped")
    end

    it "says nothing extra when the site passed" do
      assessment = assess(payload("gnomad_genome_filter" => "PASS"))

      expect(assessment.criteria.find { |c| c.code == "PM2" }.why).not_to include("flags")
    end

    it "reads a multi-filter string as a list" do
      assessment = assess(payload(
        "gnomad_genome_all" => 0.4, "gnomad_genome_filter" => "AS_VQSR;InbreedingCoeff"
      ))

      expect(assessment.not_evaluated["BA1"]).to include("InbreedingCoeff")
    end

    # The PM2 caveat reports rather than judges, so it names every flag on the
    # site — including the ones that do not block a benign call.
    it "names every flag in the PM2 caveat, not just the blocking one" do
      assessment = assess(payload("gnomad_genome_all" => 0.0, "gnomad_genome_filter" => "AC0;AS_VQSR"))

      expect(assessment.criteria.find { |c| c.code == "PM2" }.why).to include("AC0, AS_VQSR")
    end
  end

  describe "classification" do
    # ClinGen's points: PVS1 8 + PM2_Supporting 1 = 9, likely pathogenic. Richards'
    # Table 5, which this used before 2 December 2026, called the same pair
    # uncertain. A nonsense change takes no PP3 from a missense predictor.
    it "calls PVS1 with PM2 at supporting likely pathogenic on the points scale" do
      assessment = assess(payload(
        "effect" => "stopgain",
        "gene_evidence" => { "clingen_dosage" => { "classifications" => [ "Sufficient Evidence for Haploinsufficiency" ] } },
        "revel_score" => 0.95
      ))

      expect(assessment.codes).to contain_exactly("PVS1", "PM2")
      expect(assessment.classification).to eq(:likely_pathogenic)
    end

    # A phenotype specific enough for PS2 at strong also carries PP4 (both read it).
    it "calls PS2, a strong PP3, PM2 and PP4 pathogenic: 4 + 4 + 1 + 1 = 10" do
      assessment = assess(payload(
        "revel_score" => 0.95,
        "phenotype_match" => { "terms" => %w[HP:0001250], "min_genes_per_term" => 3 }
      ), inheritance: "de_novo", family: { "parentage" => { "confirmed" => %w[father mother] } })

      expect(assessment.codes).to contain_exactly("PS2", "PM2", "PP3", "PP4")
      expect(assessment.classification).to eq(:pathogenic)
    end

    it "leaves a lone supporting criterion uncertain" do
      expect(assess(payload).classification).to eq(:uncertain_significance)
    end

    # Evidence on both sides is the case an analyst most needs flagged; reporting
    # only the stronger side would hide it.
    it "reports conflicting evidence as uncertain rather than picking a side" do
      assessment = assess(payload(
        "effect" => "stopgain",
        "gene_evidence" => { "clingen_dosage" => { "classifications" => [ "Sufficient Evidence for Haploinsufficiency" ] } },
        "gnomad_genome_all" => 0.2, "gnomad_genome_nhomalt" => 400,
        "revel_score" => 0.95,
        "phenotype_match" => { "terms" => %w[HP:0001250], "min_genes_per_term" => 3 }
      ), inheritance: "de_novo", family: { "parentage" => { "confirmed" => %w[father mother] } })

      expect(assessment.codes).to include("PVS1", "PS2")
      expect(assessment.benign_codes).to include("BA1", "BS2")
      expect(assessment.classification).to eq(:uncertain_significance)
    end
  end

  describe "honesty about what it cannot do" do
    it "names every criterion it cannot compute, with the reason" do
      not_evaluated = assess(payload).not_evaluated

      expect(not_evaluated.keys).to include("PS1", "PS3", "PM1", "PM3", "PM5", "PP1", "PP4")
      expect(not_evaluated.values).to all(be_present)
    end

    # PM1 and PP4 left the static UNCOMPUTABLE list when their catalogs landed (E5,
    # F9/E3), so their reasons are now computed from the payload rather than fixed.
    # A criterion that reports the same sentence whether or not anything was looked
    # up is the failure both of those findings were about.
    it "gives PM1 and PP4 a reason that says what was actually checked" do
      not_evaluated = assess(payload).not_evaluated

      expect(not_evaluated["PM1"]).to include("no protein residue could be resolved")
      expect(not_evaluated["PP4"]).to include("no phenotype recorded")
    end
  end

  describe "thresholds" do
    it "honours a lab's own frequency cut-off" do
      strict = assess(payload("gnomad_genome_all" => 0.002), thresholds: { pm2_af: 0.005 })
      default = assess(payload("gnomad_genome_all" => 0.002))

      expect(strict.codes).to include("PM2")
      expect(default.codes).not_to include("PM2")
    end
  end

  describe "#to_payload" do
    it "renders codes, strengths, reasons, and gaps for storage" do
      rendered = assess(payload("phenotype_match" => { "terms" => %w[HP:0001250], "min_genes_per_term" => 30 }),
                        inheritance: "de_novo", family: { "parentage" => { "confirmed" => %w[father mother] } }).to_payload

      expect(rendered["acmg_classification"]).to eq("uncertain_significance")
      expect(rendered["acmg_criteria"]).to include("PS2", "PM2", "PP4")
      expect(rendered.dig("acmg_evidence", "PS2", "strength")).to eq("moderate")
      expect(rendered["acmg_not_evaluated"]).to be_a(Hash)
    end
  end

  # Richards et al. 2015 is a sequence-variant framework and ClinGen's CNV
  # standard exists because it does not transfer. Applying it anyway does not
  # merely overreach — it reads the wrong databases and manufactures evidence.
  describe "a copy-number call" do
    # The one that bites. A CNV is never in gnomAD's exome or genome
    # *small-variant* tables, so both lookups return null and PM2 fires as "absent
    # from population databases" — on the first real CNV run it fired on 7 of 8
    # candidates, every one of which the structural source had already found in
    # gnomAD-SV at around 30%.
    it "does not read absence from a small-variant table as rarity" do
      assessment = described_class.assess({
        "cnv_kind" => "loss", "cnv_length" => 3358,
        "cnv_population_frequency" => 0.267, "gnomad_frequency_evaluated" => true
      })

      expect(assessment.codes).to be_empty
      expect(assessment.all_codes).to be_empty
    end

    it "would have fired PM2 on the same payload without the copy-number key" do
      # The control. Without this the test above passes for any reason at all,
      # including the payload simply carrying no evidence.
      assessment = described_class.assess({ "gnomad_frequency_evaluated" => true })

      expect(assessment.codes.map(&:to_s)).to include("PM2")
    end

    it "says why it declined, and where the answer is instead" do
      assessment = described_class.assess({ "cnv_kind" => "gain" })

      expect(assessment.not_evaluated["ACMG/AMP"]).to match(/sequence-variant framework/)
      expect(assessment.not_evaluated["ACMG/AMP"]).to match(/cnv_classification/)
    end

    # ClinGen 2E/2I: both ends inside one gene is a sequence variant, and the
    # standard sends it to PVS1. On GIAB's trios 29 such calls in coding exons
    # (frameshifts among them) were declined here and scored uncertain there.
    describe "with both ends inside one gene" do
      def intragenic(**overrides)
        payload(
          "cnv_kind" => "loss", "cnv_length" => 95, "cnv_gene_count" => 1,
          "cnv_genes" => [ { "symbol" => "SCN2A", "relation" => "contained_by" } ],
          "cnv_coding_exon_overlap" => true, "cnv_population_matches" => 0,
          "effect" => "frameshift deletion", "gnomad_constraint_pli" => 0.99,
          **overrides
        )
      end

      it "is assessed, and reaches PVS1 on its consequence like any frameshift" do
        assessment = assess(intragenic)

        expect(assessment).not_to be_declined
        expect(assessment.codes).to include("PVS1")
      end

      it "fires PM2 only when no structural population catalog has seen it either" do
        assessment = assess(intragenic)

        pm2 = assessment.criteria.find { |c| c.code == "PM2" }
        expect(pm2.why).to include("structural-variant population catalogs")
      end

      it "withholds PM2 when a cohort reports the event at or above the bar" do
        assessment = assess(intragenic("cnv_population_matches" => 2, "cnv_population_frequency" => 0.03,
                                       "cnv_population_frequency_source" => "dgv_variants"))

        expect(assessment.codes).not_to include("PM2")
        expect(assessment.not_evaluated["PM2"]).to include("DGV", "0.03")
      end

      it "withholds PM2 on a match whose cohort states no frequency" do
        assessment = assess(intragenic("cnv_population_matches" => 1))

        expect(assessment.codes).not_to include("PM2")
        expect(assessment.not_evaluated["PM2"]).to include("state no frequency")
      end

      it "reads gnomAD-SV's allele frequency for BA1, and says it was gnomAD-SV" do
        assessment = assess(intragenic("cnv_population_matches" => 5, "cnv_gnomad_sv_frequency" => 0.27,
                                       "cnv_population_frequency" => 0.27,
                                       "cnv_population_frequency_source" => "gnomad_sv"))

        ba1 = assessment.benign_criteria.find { |c| c.code == "BA1" }
        expect(ba1.why).to include("gnomAD-SV allele frequency 0.27")
      end

      it "does not read a DGV carrier frequency as an allele frequency for BA1" do
        assessment = assess(intragenic("cnv_population_matches" => 3, "cnv_population_frequency" => 0.3,
                                       "cnv_population_frequency_source" => "dgv_variants"))

        expect(assessment.benign_codes).not_to include("BA1", "BS1")
      end

      it "stays declined when the call also contains a whole gene" do
        assessment = assess(intragenic(
          "cnv_gene_count" => 2,
          "cnv_genes" => [ { "symbol" => "SCN2A", "relation" => "contained_by" },
                           { "symbol" => "SCN3A", "relation" => "contains" } ]
        ))

        expect(assessment).to be_declined
      end

      it "stays declined when it runs off one end of the gene" do
        assessment = assess(intragenic("cnv_genes" => [ { "symbol" => "SCN2A", "relation" => "partial" } ]))

        expect(assessment).to be_declined
      end
    end
  end

  # PM2 asks whether the allele is rare. Absence from gnomAD answers that only
  # where gnomAD could see the site. On HG002's CMRG benchmark 42 of 43
  # ACMG-scored alleles sat inside a segmental duplication AND a tandem repeat
  # AND a low-complexity region — 41 in the MUC1 VNTR — and every one carried PM2
  # on absence nobody could have observed. One real candidate ranked below them.
  describe "PM2 where nothing can be genotyped" do
    def unmappable(**flags)
      described_class.assess({
        "gnomad_frequency_evaluated" => true, "context_evaluated" => true,
        "gene_symbol" => "MUC1"
      }.merge(flags.transform_keys(&:to_s)))
    end

    %w[in_segmental_duplication in_simple_repeat low_complexity_region].each do |flag|
      it "withholds PM2 inside #{flag.tr('_', ' ')}" do
        result = unmappable(flag => true)

        expect(result.all_codes).not_to include("PM2")
        expect(result.not_evaluated["PM2"]).to include("could not be genotyped")
        expect(result).to be_pm2_unmappable
      end
    end

    it "awards PM2 where the region is mappable" do
      result = unmappable(in_segmental_duplication: false, in_simple_repeat: false,
                          low_complexity_region: false)

      expect(result.all_codes).to include("PM2")
      expect(result).not_to be_pm2_unmappable
    end

    # The three-state rule holds structurally rather than by a guard: the context
    # source writes a flag only where an interval overlapped, so a run it never
    # covered has no flags to read as unmappable.
    it "awards PM2 when the context source never ran" do
      result = described_class.assess({
        "gnomad_frequency_evaluated" => true, "gene_symbol" => "MUC1"
      })

      expect(result.all_codes).to include("PM2")
      expect(result).not_to be_pm2_unmappable
    end

    # An AC0 site was sequenced and genotyped badly, and gnomAD's AC of zero still
    # bounds the frequency from above. That case stays caveated, not withheld —
    # the two must not collapse into one rule.
    it "still awards PM2 with a caveat on an AC0 site that is mappable" do
      result = described_class.assess({
        "gnomad_frequency_evaluated" => true, "context_evaluated" => true,
        "in_segmental_duplication" => false, "gnomad_exome_filter" => "AC0"
      })

      expect(result.all_codes).to include("PM2")
      expect(result.criteria.find { |c| c.code == "PM2" }.why)
        .to include("never confidently genotyped")
    end

    # in_simple_repeat and in_segmental_duplication are the flags PM2 now reads,
    # and context_evaluated? did not know about either — so a payload carrying
    # only those read as "the context source never ran" and BP3 recorded itself
    # as not queried on a run that had queried it.
    it "counts a segdup-only payload as context having been evaluated" do
      inframe = { "gnomad_frequency_evaluated" => true,
                  "effect" => "nonframeshift deletion" }

      # Nothing said whether this is a repeat, so BP3 says so.
      expect(described_class.assess(inframe).not_evaluated["BP3"])
        .to include("not queried")

      # The context source ran and found a segmental duplication but no repeat.
      # BP3 does not fire, and it must not claim it was never asked.
      result = described_class.assess(inframe.merge("in_segmental_duplication" => true))

      expect(result.not_evaluated["BP3"].to_s).not_to include("not queried")
    end

    # Only PM2. A benign criterion reading the same site errs safely: an
    # unmappable region understates commonness, never overstates it.
    it "leaves BP3 alone in the same region" do
      result = described_class.assess({
        "gnomad_frequency_evaluated" => true, "context_evaluated" => true,
        "in_simple_repeat" => true, "low_complexity_region" => true,
        "simple_repeat_period" => 60, "effect" => "nonframeshift deletion"
      })

      expect(result.all_codes).to include("BP3")
    end
  end
  # The CARD11 case from the example trio: c.2511-10C>T, which ANNOVAR types
  # `splicing` because the consequence source widens its splice region to 15 bp,
  # in a gene with pLI 1.00, and which ClinVar calls likely benign at one star. It
  # carried PVS1 at moderate strength and surfaced as a VUS.
  describe "PVS1 and the width of ANNOVAR's splice region" do
    def splice(distance:, typeseq: "splicing", **overrides)
      payload(
        "typeseq" => typeseq, "effect" => nil, "gene_symbol" => "CARD11",
        "distance_splice_junction" => distance, "gnomad_constraint_pli" => 1.0,
        **overrides
      )
    end

    it "does not treat an intronic change 10 bp from the junction as a null variant" do
      assessment = assess(splice(distance: 10))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"])
        .to include("intronic splice region, 10 bp", "canonical ±1/2", "PP3/BP4")
    end

    it "does not treat the exonic side of a junction as a null variant" do
      assessment = assess(splice(distance: 1, typeseq: "exonic;splicing",
                                 "effect" => "synonymous SNV"))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("exonic splice region, 1 bp")
    end

    it "still fires at the canonical +2 site" do
      expect(assess(splice(distance: 2)).codes).to include("PVS1")
    end

    it "still fires on a nonsense change in the exon's edge bases, by its effect" do
      assessment = assess(splice(distance: 1, typeseq: "exonic;splicing", "effect" => "stopgain"))

      expect(assessment.codes).to include("PVS1")
    end

    it "fires where VEP confirms the canonical site on MANE Select" do
      assessment = assess(splice(distance: 1, "vep_consequence" => "splice_donor_variant",
                                 "vep_mane_select" => "NM_032415.7", "vep_symbol" => "CARD11"))

      expect(assessment.codes).to include("PVS1")
    end

    it "declines when the canonical site belongs only to a minor refGene transcript" do
      assessment = assess(splice(distance: 1, "vep_consequence" => "intron_variant",
                                 "vep_mane_select" => "NM_032415.7", "vep_symbol" => "CARD11"))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"])
        .to include("MANE Select (NM_032415.7)", "intron variant", "biologically relevant")
    end

    it "does not second-guess ANNOVAR when VEP reported another gene" do
      assessment = assess(splice(distance: 1, "vep_consequence" => "intron_variant",
                                 "vep_mane_select" => "NM_000001.1", "vep_symbol" => "OTHER"))

      expect(assessment.codes).to include("PVS1")
    end
  end

  describe "PVS1 where nonsense-mediated decay is not predicted" do
    def nonsense(exon:, **overrides)
      payload(
        "effect" => "stopgain", "vep_consequence" => "stop_gained",
        "vep_mane_select" => "NM_000001.1", "vep_exon" => exon,
        "gene_evidence" => { "clingen_dosage" => {
          "classifications" => [ "Sufficient Evidence for Haploinsufficiency" ]
        } },
        **overrides
      )
    end

    def pvs1_of(assessment) = assessment.criteria.find { |c| c.code == "PVS1" }

    it "keeps very strong upstream of the last exon" do
      expect(pvs1_of(assess(nonsense(exon: "11/12"))).strength).to eq(:very_strong)
    end

    it "downgrades to strong in the last exon" do
      criterion = pvs1_of(assess(nonsense(exon: "12/12")))

      expect(criterion.strength).to eq(:strong)
      expect(criterion.why).to include("last exon (exon 12/12)", "downgraded to strong",
                                       "50-nucleotide rule", "not checked")
    end

    it "treats a single-exon gene the same way" do
      expect(pvs1_of(assess(nonsense(exon: "1/1"))).why).to include("only exon")
    end

    it "claims nothing for a change spanning two exons" do
      expect(pvs1_of(assess(nonsense(exon: "11-12/12"))).strength).to eq(:very_strong)
    end

    it "leaves a constraint-only moderate call at moderate, and says why" do
      criterion = pvs1_of(assess(nonsense(exon: "12/12", "gene_evidence" => nil,
                                          "gnomad_constraint_pli" => 0.99)))

      expect(criterion.strength).to eq(:moderate)
      expect(criterion.why).to include("allows at most strong")
    end

    it "declines when VEP calls the MANE transcript something milder" do
      assessment = assess(nonsense(exon: "12/12", "vep_consequence" => "missense_variant"))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.not_evaluated["PVS1"]).to include("stopgain on a refGene transcript")
    end
  end

  describe "BP6, PP5's mirror" do
    def clinvar(significance, stars: 1, **overrides)
      payload("clinvar_clnsig" => significance, "clinvar_review_stars" => stars, **overrides)
    end

    it "fires on a reviewed benign-side record" do
      assessment = assess(clinvar("Likely_benign"))

      expect(assessment.benign_codes).to include("BP6")
      expect(assessment.not_evaluated["PP5"]).to include("benign side, which BP6 reads")
    end

    it "needs the same review bar PP5 does" do
      assessment = assess(clinvar("Benign", stars: 0))

      expect(assessment.benign_codes).not_to include("BP6")
      expect(assessment.not_evaluated["BP6"]).to include("0 review star(s)")
    end

    it "says why it is silent on a pathogenic record" do
      assessment = assess(clinvar("Pathogenic"))

      expect(assessment.not_evaluated["BP6"]).to include("pathogenic side, which PP5 reads")
    end

    it "treats a conflicting record as neither side" do
      assessment = assess(clinvar("Conflicting_classifications_of_pathogenicity"))

      expect(assessment.all_codes).not_to include("PP5", "BP6")
      expect(assessment.not_evaluated["PP5"]).to include("conflict")
      expect(assessment.not_evaluated["BP6"]).to include("conflict")
    end

    it "refuses when the submissions behind the aggregate span both sides" do
      assessment = assess(clinvar("Likely_benign", "clinvar_submissions" => {
        "conflict" => "medically_significant",
        "classifications" => { "Likely benign" => 2, "Pathogenic" => 1 }
      }))

      expect(assessment.benign_codes).not_to include("BP6")
      expect(assessment.not_evaluated["BP6"]).to include("span pathogenic and benign")
    end
  end

  describe "the suggestion beside ClinVar's own call" do
    it "records that the CARD11 suggestion and ClinVar part" do
      assessment = assess(payload(
        "typeseq" => "splicing", "effect" => nil, "gene_symbol" => "CARD11",
        "distance_splice_junction" => 10, "gnomad_constraint_pli" => 1.0,
        "clinvar_clnsig" => "Likely_benign", "clinvar_review_stars" => 1
      ))

      expect(assessment.codes).not_to include("PVS1")
      expect(assessment.clinvar_comparison).to include(
        "clinvar" => "Likely benign", "stars" => 1, "clinvar_side" => "benign",
        "suggested_side" => "uncertain", "agrees" => false
      )
      expect(assessment.to_payload["acmg_clinvar_comparison"]).to eq(assessment.clinvar_comparison)
    end

    it "records agreement as a fact too" do
      assessment = assess(payload("clinvar_clnsig" => "Benign", "clinvar_review_stars" => 2,
                                  "gnomad_exome_all" => 0.2, "gnomad_exome_af_grpmax" => 0.3))

      expect(assessment.clinvar_comparison).to include("agrees" => true, "suggested_side" => "benign")
    end

    it "says nothing beside an unreviewed or uncertain record" do
      expect(assess(payload("clinvar_clnsig" => "Benign", "clinvar_review_stars" => 0))
        .clinvar_comparison).to be_nil
      expect(assess(payload("clinvar_clnsig" => "Uncertain_significance", "clinvar_review_stars" => 2))
        .clinvar_comparison).to be_nil
    end
  end

  describe "protein-level criteria on changes that are not missense" do
    def residue(ref:, alt:, effect:, **overrides)
      payload(
        "effect" => effect, "protein_position" => 123, "protein_ref" => ref, "protein_alt" => alt,
        "clinvar_residue" => {
          "same_change" => [], "window" => 5, "pathogenic_in_window" => 4, "benign_in_window" => 0,
          "other_changes" => [ { "change" => "p.Arg123Trp", "classification" => "pathogenic",
                                 "significance" => "Pathogenic", "stars" => 2, "variation_id" => 1 } ]
        },
        "protein_features" => [ { "assertable" => true, "describe" => "active site" } ],
        **overrides
      )
    end

    it "keeps PM5 off a premature stop at a residue with a pathogenic missense" do
      assessment = assess(residue(ref: "Arg", alt: "Ter", effect: "stopgain"))

      expect(assessment.codes).not_to include("PM5")
      expect(assessment.not_evaluated["PM5"]).to include("p.Arg123Ter is a premature stop")
    end

    it "keeps PM1 off a synonymous change in a hot spot" do
      assessment = assess(residue(ref: "Arg", alt: "Arg", effect: "synonymous SNV"))

      expect(assessment.codes).not_to include("PM1")
      expect(assessment.not_evaluated["PM1"]).to include("leaves the residue unchanged")
    end

    it "keeps PM1 off a frameshift that has a position but no substitution" do
      assessment = assess(residue(ref: nil, alt: nil, effect: "frameshift deletion"))

      expect(assessment.codes).not_to include("PM1")
      expect(assessment.not_evaluated["PM1"]).to include("does not make an amino acid substitution")
    end

    it "still reads PM5 and PM1 for a missense change" do
      assessment = assess(residue(ref: "Arg", alt: "Gln", effect: "nonsynonymous SNV"))

      # The hot spot stands down for PM5, and the UniProt active site still answers.
      expect(assessment.codes).to include("PM5", "PM1")
      expect(assessment.criteria.find { |c| c.code == "PM1" }.why).to include("active site")
    end
  end
  # X8. SpliceAI at ClinGen's calibrated cut-offs (Walker et al. 2023) reads the
  # splice-region changes PVS1 no longer covers.
  describe "SpliceAI" do
    def spliced(score, **overrides)
      payload("typeseq" => "splicing", "effect" => nil, "gene_symbol" => "CARD11",
              "distance_splice_junction" => 10, "spliceai_ds_max" => score,
              "spliceai_gene" => "CARD11", "spliceai_evaluated" => true, **overrides)
    end

    it "supports PP3 at a delta of 0.2 or more, and withholds BP4" do
      assessment = assess(spliced(0.41))

      pp3 = assessment.criteria.find { |c| c.code == "PP3" }
      expect(pp3.why).to include("SpliceAI delta 0.41 in CARD11 predicts a splicing change", "Walker")
      expect(assessment.not_evaluated["BP4"]).to include("predicts a splicing change")
      expect(assessment.not_evaluated["PVS1"]).to include("SpliceAI's delta (0.41) reads it under PP3/BP4")
    end

    it "supports BP4 for a splice-region change at 0.1 or less" do
      assessment = assess(spliced(0.03))

      expect(assessment.benign_codes).to include("BP4")
      expect(assessment.codes).not_to include("PP3")
    end

    it "claims neither between the two cut-offs" do
      assessment = assess(spliced(0.15))

      expect(assessment.all_codes).not_to include("PP3", "BP4")
    end

    it "says when SpliceAI was asked and had no score, or was not run" do
      expect(assess(spliced(nil)).not_evaluated["BP4"]).to include("no precomputed score")
      never_run = spliced(nil).except("spliceai_ds_max", "spliceai_gene", "spliceai_evaluated")
      expect(assess(never_run).not_evaluated["BP4"]).to include("no splicing predictor")
    end

    it "carries PP3 once, with both reasons, when the protein and splicing both read damaging" do
      assessment = assess(payload("revel_score" => 0.9, "cadd_phred" => 30, "sift_pred" => "D",
                                  "spliceai_ds_max" => 0.5))

      pp3 = assessment.criteria.select { |c| c.code == "PP3" }
      expect(pp3.size).to eq(1)
      expect(pp3.first.why).to include("REVEL 0.900", "SpliceAI delta 0.50")
      expect(pp3.first.strength).to eq(:moderate)
    end

    it "lets BP7 read a synonymous change in the splice region when SpliceAI says no change" do
      synonymous = { "typeseq" => "exonic;splicing", "effect" => "synonymous SNV", "phylop100way" => -0.5 }

      expect(assess(payload(**synonymous)).benign_codes).not_to include("BP7")
      expect(assess(payload(**synonymous, "spliceai_ds_max" => 0.02)).benign_criteria.find { |c| c.code == "BP7" }.why)
        .to include("SpliceAI delta 0.02", "not conserved")
      expect(assess(payload(**synonymous, "spliceai_ds_max" => 0.3)).benign_codes).not_to include("BP7")
    end
  end
end
