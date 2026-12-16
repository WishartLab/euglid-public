# Suggests ACMG/AMP evidence codes for one allele from the annotations already on
# it. Pure: a payload hash in, an assessment out, no database and no I/O.
#
# What this is for. A trio run leaves a few hundred variants past the filter
# cascade, and the next step in every rare-disease workflow is the same manual
# loop — look up frequency, look up the predictors, look up ClinVar, check the
# gene, decide which criteria apply. Every input to that loop is already in the
# payload by the time the cascade has run. This assembles them into the codes an
# analyst would assign, with the reason attached to each.
#
# What this is NOT. It does not classify variants. `classification` here is the
# arithmetic of Richards et al. 2015 Table 5 applied to the codes below, and it is
# a starting point for a human, not a result. The analyst's own call lives in
# `variant_assessments`, is entered by a person, and is the only classification
# this system treats as authoritative. Nothing downstream reads this as truth.
#
# Three honesty rules the rest of the pipeline also follows:
#
# 1. A criterion that cannot be computed from the available fields is reported in
#    `not_evaluated` with the reason, never silently omitted. An analyst reading a
#    variant with no PS3 must be able to tell "no functional studies support this"
#    from "this pipeline cannot read functional studies" — they mean opposite
#    things.
# 2. A criterion is only asserted when the field it depends on was actually looked
#    up. A missing gnomAD frequency because the source never ran is not evidence of
#    rarity, so PM2 requires the frequency fields to be present-and-null (looked up,
#    no match), not merely absent.
# 3. Where a rule is an approximation of the published criterion, the `why` string
#    says so. PP2 below stands in for a gene-level missense-intolerance judgement
#    that ACMG expects a curator to make.
class AcmgEvidence
  # Assigned strength, which is not always the strength the code's letter implies:
  # ClinGen's SVI working group recalibrated several of the 2015 criteria, and
  # PM2 in particular is now supporting rather than moderate. The letter is kept
  # because that is what analysts and journals write; the strength is what the
  # combining rules count.
  STRENGTHS = %i[very_strong strong moderate supporting].freeze

  Criterion = Data.define(:code, :strength, :why)

  # The key under which this class records that the whole framework does not
  # apply, as distinct from a single criterion it could not compute.
  FRAMEWORK_DECLINED = "ACMG/AMP".freeze

  # The sentence PM2 records when it declines for mappability. A constant because
  # the annotator counts these for the receipt, and counting by matching prose is
  # a tally that breaks the next time the prose is improved.
  PM2_UNMAPPABLE = "absence from gnomAD reflects what could not be genotyped " \
                   "rather than what is rare".freeze

  Assessment = Data.define(:criteria, :benign_criteria, :classification, :not_evaluated,
                           :clinvar_comparison, :specification) do
    def codes = criteria.map(&:code)
    def benign_codes = benign_criteria.map(&:code)
    def all_codes = codes + benign_codes

    # True when the framework itself was declined, not merely when nothing fired.
    # A declined assessment carries no classification: writing "uncertain
    # significance" would report an ACMG call on a variant ACMG was never applied
    # to, which is the confusion the refusal exists to prevent.
    def declined? = not_evaluated.key?(FRAMEWORK_DECLINED)

    # PM2 was withheld because nothing could be genotyped here. Distinct from PM2
    # simply not firing: the allele may well be rare, and no one can tell.
    def pm2_unmappable? = not_evaluated["PM2"].to_s.include?(PM2_UNMAPPABLE)

    def to_payload
      return { "acmg_not_evaluated" => not_evaluated } if declined?

      {
        "acmg_classification" => classification.to_s,
        "acmg_criteria" => all_codes,
        "acmg_evidence" => (criteria + benign_criteria).to_h do |criterion|
          [ criterion.code, { "strength" => criterion.strength.to_s, "why" => criterion.why } ]
        end,
        "acmg_not_evaluated" => not_evaluated,
        "acmg_clinvar_comparison" => clinvar_comparison,
        "acmg_specification" => specification
      }.compact
    end
  end

  # Every threshold a lab might reasonably disagree with, in one place. Passed
  # through rather than read from a constant inside the rules so a study can state
  # its cut-offs in a methods section and a spec can vary one at a time.
  DEFAULTS = {
    # Frequency. BA1/BS1 are the ACMG stand-alone and strong benign rules; pm2_af
    # is "absent or extremely low", which for a recessive condition is not zero.
    ba1_af: 0.05,
    bs1_af: 0.01,
    pm2_af: 0.0001,
    bs2_nhomalt: 5,
    # Computational, for a missense change: the one calibrated tool PP3 and BP4
    # read (MISSENSE_CALIBRATIONS). ClinGen asks for a single tool chosen before
    # any result is seen (Pejaver et al. 2022); REVEL is the default because it
    # reaches strong in both directions and most expert panels use it.
    missense_predictor: "revel",
    # BP7's "not conserved".
    phylop_unconserved: 0.0,
    # SpliceAI's maximum delta score, at the cut-offs ClinGen's splicing subgroup
    # calibrated (Walker et al. 2023): 0.2 or more supports a splicing change
    # (PP3), 0.1 or less its absence (BP4, and BP7 for a synonymous change).
    spliceai_pathogenic: 0.2,
    spliceai_benign: 0.1,
    # Expression. Below this share of transcripts covering the base, a predicted
    # null is more likely an artefact of an unexpressed exon than a real one.
    pext_expressed: 0.1,
    # Gene level, from gnomAD constraint.
    pli_haploinsufficient: 0.9,
    mis_z_constrained: 3.09,
    # ClinVar. Stars below this are single-submitter with no assertion criteria,
    # which is not what PP5 means by "reputable source".
    clinvar_min_stars: 1,
    # PS1 and PM5 rest on somebody else's classification, so they are held to the
    # same review bar PP5 is: a single submitter with no assertion criteria is not
    # "a known pathogenic variant".
    ps1_min_stars: 1,
    # PM1's hot-spot half. Three pathogenic changes is a pattern rather than an
    # instance — one is what PS1 and PM5 already read — and the window is regional
    # because that is how a curator reads "mutational hot spot": neither variant
    # the NeWGS paper assigns PM1 to is itself in ClinVar, and a per-residue rule
    # fires on neither.
    #
    # **These two numbers were chosen with those ten published cases in view**, at
    # which they agree with the curators 10 of 10. That is a calibration, not a
    # validation: at a window of 5 and a floor of 2 the rule over-calls DST
    # p.Gln202Lys, so the floor turns on a single case. Across the whole ClinVar
    # index the rule fires on 13% of residues that carry any classified change —
    # and on far fewer of a real run's variants, most of which land where ClinVar
    # has nothing. Both numbers are here so a lab can disagree with them, and the
    # counts that decided travel in the evidence string.
    pm1_hotspot_pathogenic: 3,
    # PP4 asks for a phenotype "highly specific for a disease with a single genetic
    # etiology". A matched HPO term annotated to more genes than this is not
    # specific — every patient with a seizure disorder overlaps HP:0001250, which
    # HPO annotates to thousands of genes, and PP4 firing on all of them is noise
    # with a criterion's name on it. The count that decided is reported in the
    # evidence string, so a reviewer can disagree with the number rather than only
    # with the verdict.
    pp4_max_genes_per_term: 50,
    # The de novo points' "highly specific" from the in-house match: the narrowest
    # matched term annotated to this few genes. Above it, up to the PP4 ceiling, is
    # "consistent"; beyond that, "genetically heterogeneous" (ClinGen SVI de novo).
    de_novo_specific_genes: 5
  }.freeze

  # Calibrated score intervals for PP3 and BP4 on a missense change, strongest
  # first. Lower bounds are inclusive for PP3 and upper bounds for BP4, as the
  # published intervals are written.
  #
  #   REVEL           Pejaver et al., Am J Hum Genet 2022;109:2163, Table 2
  #   AlphaMissense   Bergquist et al., Genet Med 2025;27:101402, Table 1. Its
  #                   +3 and -3 point intervals are read as moderate, the
  #                   nearest named strength below them.
  #
  # REVEL's BP4 very strong interval (<= 0.003) is held at strong
  # (COMPUTATIONAL_CEILING): one prediction would otherwise make a variant benign
  # on its own, and a calibrated predictor is still one line of evidence.
  MISSENSE_CALIBRATIONS = {
    "revel" => {
      key: "revel_score", name: "REVEL", source: "Pejaver et al. 2022",
      pathogenic: [ [ 0.932, :strong ], [ 0.773, :moderate ], [ 0.644, :supporting ] ],
      benign: [ [ 0.003, :very_strong ], [ 0.016, :strong ], [ 0.183, :moderate ], [ 0.290, :supporting ] ]
    },
    "alphamissense" => {
      key: "alphamissense_score", name: "AlphaMissense", source: "Bergquist et al. 2025",
      pathogenic: [ [ 0.990, :strong ], [ 0.906, :moderate ], [ 0.792, :supporting ] ],
      benign: [ [ 0.099, :moderate ], [ 0.169, :supporting ] ]
    }
  }.freeze
  COMPUTATIONAL_CEILING = :strong

  # gnomAD LoF curation verdicts that contradict PVS1's premise. "Uncertain" is
  # included on purpose: the curator looked and could not say this is a true null,
  # and asserting the guideline's strongest criterion over a recorded "we could not
  # tell" is not defensible. The corroborating verdicts — LoF, Likely LoF — are left
  # to fall through, because confirming the premise is not the same as licensing a
  # stronger call than the dosage evidence already supports.
  LOF_CURATION_REFUTES = [ "Not LoF", "Likely not LoF", "Uncertain" ].freeze

  # PP5's "reputable source" in the sense the criterion means it: a laboratory that
  # tested a patient, or a curation effort. A literature-only entry can carry
  # assertion criteria and so earn a review star without anyone having run the assay.
  CLINICAL_METHODS = [ "clinical testing", "curation", "provider interpretation" ].freeze

  # ANNOVAR's exonic_variant_function vocabulary.
  NULL_EFFECTS = [ "stopgain", "frameshift insertion", "frameshift deletion",
                  "frameshift block substitution" ].freeze
  INFRAME_EFFECTS = [ "nonframeshift insertion", "nonframeshift deletion",
                     "nonframeshift block substitution" ].freeze
  MISSENSE_EFFECTS = [ "nonsynonymous SNV" ].freeze
  SYNONYMOUS_EFFECTS = [ "synonymous SNV" ].freeze
  STOPLOSS_EFFECTS = [ "stoploss" ].freeze

  # The canonical splice sites, the only splice positions PVS1 covers: the two
  # intronic bases at each side of a junction (Abou Tayoun et al. 2018). ANNOVAR's
  # `splicing` region is wider than that here, because the consequence source runs
  # it with `--splicing_threshold 15 --exonicsplicing` for the cascade's
  # splice-region pass, so the region alone says only "within 15 bp of an exon edge".
  CANONICAL_SPLICE_DISTANCE = 2

  # VEP's terms for the same two classes on the transcript it picked, which is MANE
  # Select where the gene has one. PVS1 is read against that transcript: a null
  # effect that only a minor refGene isoform carries is the ClinGen PVS1 tree's
  # "exon absent from the biologically relevant transcript" branch.
  VEP_SPLICE_SITE_TERMS = %w[splice_donor_variant splice_acceptor_variant].freeze
  VEP_NULL_TERMS = (%w[stop_gained frameshift_variant] + VEP_SPLICE_SITE_TERMS).freeze

  # Criteria this pipeline cannot compute, and why. Listed so a reader can see the
  # boundary of the automation rather than infer it from silence.
  UNCOMPUTABLE = {
    "PS3" => "functional studies — not machine readable",
    "PS4" => "case-control enrichment — needs cohort data",
    "BS3" => "functional studies showing no impact — not machine readable",
    "BP1" => "missense in a truncating-only gene — needs per-gene mechanism curation",
    "BP5" => "alternate molecular basis found in the case — clinical judgement"
  }.freeze

  # The four criteria that read the family (2026-11-17): the second variant of a
  # recessive pair and its phase (PM3, BP2), and who in the family is affected and
  # carries it (PP1, BS4). AcmgEvidenceRunAnnotator supplies that as `family:`;
  # a caller that supplies none gets these reasons, as before.
  FAMILY_GAPS = {
    "PM3" => "in trans with a pathogenic variant — needs the run's phasing and the second variant, which were not supplied",
    "PP1" => "co-segregation with disease — needs the family's genotypes and affected status, which were not supplied",
    "BS4" => "lack of segregation — needs the family's genotypes and affected status, which were not supplied",
    "BP2" => "in trans or in cis with a pathogenic variant — needs the run's phasing, which was not supplied"
  }.freeze

  # ClinGen SVI's PM3 recommendation (v1.0): points for each observation, then a
  # strength from the total.
  PM3_STRENGTH = [ [ 4.0, :very_strong ], [ 2.0, :strong ], [ 1.0, :moderate ], [ 0.5, :supporting ] ].freeze
  # Affected relatives carrying the variant, read as informative meioses, at the
  # counts Jarvik and Browning (AJHG 2016) give for supporting, moderate and strong.
  PP1_STRENGTH = [ [ 7, :strong ], [ 5, :moderate ], [ 3, :supporting ] ].freeze

  # `family` is what AcmgEvidenceRunAnnotator reads from the run for one allele:
  #   "partners"       => the other variants of its compound-het pair, each
  #                       { "status", "clinvar", "stars", "gene" }
  #   "cis_pathogenic" => variants of the same gene from the same parent, each
  #                       { "clinvar", "stars", "gene", "parent" }
  #   "relatives"      => affected relatives other than the proband, as names
  #                       under "affected_carriers", "affected_noncarriers" and
  #                       "affected_uncalled"
  #
  # `specification` is the ClinGen expert panel's rules for the allele's gene
  # (ClingenSpecification, compiled), or nil where no panel has released one.
  def self.assess(payload, inheritance: nil, thresholds: {}, family: nil, specification: nil)
    new(payload, inheritance: inheritance, thresholds: thresholds, family: family,
                 specification: specification).assess
  end

  def initialize(payload, inheritance: nil, thresholds: {}, family: nil, specification: nil)
    @payload = payload || {}
    @inheritance = inheritance.to_s.presence
    @t = DEFAULTS.merge(thresholds.to_h.symbolize_keys)
    @family = family
    @rules = specification && ClingenSpecification::Rules.new(specification)
    # What the panel's rules changed, for the record and the evidence panel.
    @panel_changes = []
    @panel_cut_offs = {}
    @not_evaluated = UNCOMPUTABLE.dup
    # Which codes have fired so far this assessment. PM1's hot-spot route reads it
    # to avoid asserting the same residue evidence twice; the criteria are
    # evaluated in a fixed order for exactly that reason.
    @fired = Set.new
  end

  def assess
    return copy_number_refusal if copy_number? && !intragenic_copy_number?

    # PS1 before PM5, and PM1 after both: the three read one lookup and ACMG makes
    # them mutually exclusive in that order. A residue with a known pathogenic
    # substitution identical to this one is PS1; a different one is PM5; and the
    # hot-spot reading of PM1 is what is left when neither single variant matches.
    pathogenic = panel_strengths([ pvs1, ps1, ps2_or_pm6, pm5, pm1, pm2, pm3, pm4, pp1, pp2, pp3, pp4, pp5 ].compact)
    benign = panel_strengths([ ba1, bs1, bs2, bs4, bp2, bp3, bp4, bp6, bp7 ].compact)
    classification = classify(pathogenic, benign)
    Assessment.new(
      criteria: pathogenic, benign_criteria: benign,
      classification: classification, not_evaluated: @not_evaluated,
      clinvar_comparison: clinvar_comparison(classification),
      specification: specification_record
    )
  end

  # Richards et al. 2015 is a framework for *sequence* variants, and ClinGen's CNV
  # standard exists because it does not transfer. Applying it anyway is not merely
  # out of scope — it produces confident wrong evidence, because the criteria read
  # the wrong databases.
  #
  # PM2 is the one that bites. A copy-number call is never in gnomAD's exome or
  # genome *small-variant* tables, so the lookup returns null and PM2 fires as
  # "absent from population databases" — on the first real CNV run it fired on 7 of
  # 8 candidates, every one of which the structural source had already found in
  # gnomAD-SV at around 30%. "Looked up in a database that cannot contain it" is
  # not evidence of rarity.
  #
  # Refused rather than skipped silently, and refused here rather than in the
  # annotator, so that anyone calling this class directly gets the same answer.
  # ClingenCnvScore is what scores these, and the reason is on the record.
  def copy_number?
    payload["cnv_kind"].present?
  end

  # Except where ClinGen's own CNV standard says the call is a sequence variant:
  # both ends inside one gene (section 2E, or 2I for a gain), which it sends to
  # PVS1 under the SVI specifications. Those are assessed here, and the hazard the
  # refusal guards against is met head on instead: their frequency is read from
  # the structural catalogs as well as gnomAD's small-variant tables, so PM2 fires
  # only on an event no population catalog has seen. ClingenCnvScore.intragenic?
  # is the one definition, so the two frameworks never both claim a call.
  def intragenic_copy_number?
    copy_number? && ClingenCnvScore.intragenic?(payload)
  end

  def copy_number_refusal
    Assessment.new(
      criteria: [], benign_criteria: [], classification: nil, clinvar_comparison: nil, specification: nil,
      not_evaluated: { FRAMEWORK_DECLINED =>
        "a copy-number call — Richards et al. 2015 is a sequence-variant framework " \
        "and its criteria read databases a CNV cannot appear in. Scored by the " \
        "ClinGen CNV standard instead; see cnv_classification." }
    )
  end

  private

  attr_reader :payload

  # --- pathogenic criteria -------------------------------------------------

  # PVS1: a null variant where loss of function is a known disease mechanism.
  #
  # The second half is the part that matters. A nonsense variant in a gene that
  # tolerates LOF is not PVS1, and asserting it there is the single most common way
  # an automated classifier overcalls pathogenicity. Evidence that LOF is the
  # mechanism comes from ClinGen's dosage curation where it exists; gnomAD pLI is
  # used only as a fallback and only at moderate strength, because constraint is a
  # population observation, not a curated statement about disease mechanism.
  def pvs1
    unless null_variant?
      splice = splice_region_refusal
      @not_evaluated["PVS1"] = splice if splice
      return nil
    end
    if (elsewhere = null_off_mane)
      @not_evaluated["PVS1"] = elsewhere
      return nil
    end

    # A human curator outranks both of the automated checks below. gnomAD's LoF
    # curation is 734 variants for the whole genome, but 519 of them — 71% — are
    # verdicts that this predicted null is not one, which is precisely the premise
    # PVS1 rests on. Where a curator has looked at this exact allele in this exact
    # gene, their answer settles it.
    verdict = string("gnomad_lof_curation_verdict")
    if verdict && LOF_CURATION_REFUTES.any? { |value| verdict.casecmp?(value) }
      flags = Array(payload["gnomad_lof_curation_flags"]).presence
      @not_evaluated["PVS1"] = "gnomAD curators reviewed this exact variant and recorded " \
                               "#{verdict.downcase}#{" (#{flags.join('; ')})" if flags}"
      return nil
    end

    # gnomAD's own LOFTEE verdict comes first. LC means gnomAD looked at this
    # exact predicted LoF and decided it probably is not one — a single-exon gene,
    # a rescued splice site, an unlikely ORF — and asserting the strongest
    # criterion in the guideline over that judgement is not defensible.
    if string("pext_loftee") == "LC"
      flags = string("pext_loftee_flags")
      @not_evaluated["PVS1"] = "gnomAD LOFTEE calls this a low-confidence loss of function" \
                               "#{" (#{flags})" if flags}"
      return nil
    end

    # An exon almost nothing transcribes is the ClinGen PVS1 decision tree's
    # "not expressed" branch. Reported rather than applied as a veto, because the
    # cut-off is a judgement and 0.1 is only a common one.
    pext = number("pext_mean")
    if pext && pext < @t[:pext_expressed]
      @not_evaluated["PVS1"] = "#{effect_label} in #{gene_label}, but the affected base is " \
                               "expressed in only #{format('%.1f%%', pext * 100)} of transcripts " \
                               "(gnomAD pext) — likely not a true null"
      return nil
    end

    dosage = clingen_haploinsufficiency
    if dosage == :sufficient
      pvs1_criterion(:very_strong,
                     "#{effect_label} in #{gene_label}, which ClinGen curates as having " \
                     "sufficient evidence for haploinsufficiency")
    elsif (pli = number("gnomad_constraint_pli")) && pli >= @t[:pli_haploinsufficient]
      pvs1_criterion(:moderate,
                     "#{effect_label} in #{gene_label}, LOF-intolerant in gnomAD " \
                     "(pLI #{format('%.2f', pli)}) but not curated by ClinGen for dosage — " \
                     "downgraded from very strong because constraint is not a mechanism claim")
    elsif dosage == :none
      @not_evaluated["PVS1"] = "#{effect_label}, but ClinGen reports no evidence for " \
                               "haploinsufficiency in #{gene_label}"
      nil
    else
      @not_evaluated["PVS1"] = "#{effect_label}, but no dosage curation or constraint " \
                               "score available for #{gene_label} to establish LOF as the mechanism"
      nil
    end
  end

  # The ClinGen PVS1 tree's first question about a nonsense or frameshift change:
  # is nonsense-mediated decay predicted? A premature stop in the last exon, or in
  # a gene with one exon, leaves no downstream junction to trigger it, so the
  # transcript may still make a truncated protein and the tree tops out at strong.
  # The rest of that branch (is the lost region critical, is more than 10% of the
  # protein removed) needs protein-level curation this does not have, and the
  # 50-nucleotide rule in the penultimate exon needs cDNA positions; both are named
  # as unchecked rather than assumed.
  def pvs1_criterion(strength, why)
    escape = nmd_escape
    return criterion("PVS1", strength, why) unless escape

    capped = strength == :very_strong ? :strong : strength
    verdict = capped == strength ? "which allows at most strong" : "so downgraded to strong"
    criterion("PVS1", capped,
              "#{why}; but it is in the #{escape} of #{transcript_label}, where nonsense-" \
              "mediated decay is not predicted, #{verdict} (ClinGen PVS1 tree). Whether the " \
              "lost region is critical, and the 50-nucleotide rule in the penultimate exon, " \
              "are not checked")
  end

  def nmd_escape
    return nil unless NULL_EFFECTS.include?(effect)
    return nil unless vep_terms.intersect?(%w[stop_gained frameshift_variant])

    exon = string("vep_exon")
    return nil if exon.nil?

    # "12/12", or "11-12/12" for a change spanning two exons, where the stop's
    # position is not known from this alone and nothing is claimed.
    affected, total = exon.split("/", 2)
    affected = Integer(affected.to_s, exception: false)
    total = Integer(total.to_s, exception: false)
    return nil unless affected && total && affected == total

    total == 1 ? "only exon" : "last exon (exon #{exon})"
  end

  # Why a variant ANNOVAR placed in a splice region is not a null variant. Since F3
  # that region is 15 bp either side of an exon edge, and on the example trio's
  # candidates it carried PVS1 onto intronic changes at +10 that ClinVar calls
  # likely benign. What those changes do to splicing is a splicing predictor's
  # question, and the answer feeds PP3 or BP4, not PVS1.
  def splice_region_refusal
    regions = typeseq.to_s.split(";")
    return nil unless regions.include?("splicing")

    distance = number("distance_splice_junction")
    side = regions.include?("exonic") ? "exonic" : "intronic"
    at = distance ? "#{distance.to_i} bp from the exon edge" : "near an exon edge"
    reader = splice_score ? "SpliceAI's delta (#{format('%.2f', splice_score)}) reads it under PP3/BP4" \
                          : "it is a splicing predictor's question (PP3/BP4), not PVS1's"
    "#{side} splice region, #{at}: outside the canonical ±1/2 sites PVS1 covers, so #{reader}"
  end

  # ANNOVAR reports the most severe effect over every refGene transcript, which is
  # how a nonsense change in a minor isoform becomes PVS1 on the gene. Where VEP
  # picked the gene's MANE Select transcript and calls something milder there, the
  # null effect is not on the transcript ClinGen's PVS1 tree reads first, and the
  # strongest criterion in the guideline is not asserted from the minor one.
  def null_off_mane
    mane = string("vep_mane_select")
    return nil if mane.nil? || vep_terms.empty?
    return nil if vep_terms.intersect?(VEP_NULL_TERMS)

    symbol = string("vep_symbol")
    return nil if symbol && string("gene_symbol") && symbol != string("gene_symbol")

    "#{effect_label} on a refGene transcript of #{gene_label}, but on MANE Select " \
      "(#{mane}) VEP calls it #{vep_terms.first.tr('_', ' ')}: the null effect is not on the " \
      "transcript ClinGen's PVS1 tree treats as biologically relevant"
  end

  def vep_terms
    string("vep_consequence").to_s.split(/[,&]/).map(&:strip).reject(&:empty?)
  end

  def transcript_label
    mane = string("vep_mane_select")
    return "MANE Select (#{mane})" if mane

    string("vep_transcript") || "the transcript VEP picked"
  end

  # PS2 / PM6: de novo, weighed as ClinGen's de novo recommendation does (SVI,
  # "Recommendation for de novo criteria (PS2 & PM6)", v1.1, 2018, revised 2021).
  # Each de novo occurrence earns points by how well the patient's phenotype fits
  # the gene and by whether the parental relationships are confirmed
  # (DE_NOVO_POINTS); the sum is read as a strength (0.5 supporting, 1 moderate,
  # 2 strong, 4 very strong). Confirmed parentage is PS2 at that strength,
  # unconfirmed is PM6. Parentage is confirmed when the family check (FamilyCheck)
  # found both declared parents to be the proband's.
  #
  # Until 3 December 2026 any recorded phenotype earned PS2 at strong. On the
  # public example (CEPH trio, five epilepsy terms) that made seven artefactual de
  # novo variants likely pathogenic, four in genes nothing links to the phenotype.
  #
  # The recommendation's other rules, as applied here: a variant not tested in
  # both parents (a parent's no-call, `de_novo_unconfirmed`) earns no points, and
  # nor does one whose reads fail slivar's de novo test (`de_novo_low_support`:
  # the recommendation's points are for a de novo occurrence, and the reads do not
  # establish one); a
  # phenotype not consistent with the gene earns none; a de novo in a gene known
  # only for recessive disease, with no second variant, drops one level. Only this
  # proband is counted: other reported de novo occurrences are for a reviewer.
  DE_NOVO_POINTS = {
    specific: [ 2.0, 1.0 ], consistent: [ 1.0, 0.5 ], heterogeneous: [ 0.5, 0.25 ], inconsistent: [ 0.0, 0.0 ]
  }.freeze
  DE_NOVO_STRENGTHS = [ [ 4.0, :very_strong ], [ 2.0, :strong ], [ 1.0, :moderate ], [ 0.5, :supporting ] ].freeze
  DE_NOVO_FIT_WORDS = {
    specific: "highly specific for the gene", consistent: "consistent with the gene but not highly specific",
    heterogeneous: "consistent with the gene but not highly specific, and genetically heterogeneous",
    inconsistent: "not consistent with the gene"
  }.freeze

  def ps2_or_pm6
    unless [ RunVariant::DE_NOVO, RunVariant::DE_NOVO_UNCONFIRMED, RunVariant::DE_NOVO_LOW_SUPPORT ].include?(@inheritance)
      @not_evaluated["PS2"] = @inheritance ? "inheritance is #{@inheritance}, not de novo"
                                           : "no trio inheritance derived for this run"
      return nil
    end
    if parent_problem
      code = @inheritance == "de_novo" ? "PS2" : "PM6"
      @not_evaluated[code] = "de novo rests on both parents being the proband's, and the family check " \
                             "found that #{parent_problem}, so #{code} is not counted"
      return nil
    end
    if @inheritance == "de_novo_unconfirmed"
      @not_evaluated["PM6"] = "absent from both parents' calls, but a parent had no call here, so the variant " \
                              "was not tested in both parents; ClinGen's de novo recommendation awards no points then"
      return nil
    end
    if @inheritance == RunVariant::DE_NOVO_LOW_SUPPORT
      @not_evaluated["PS2"] = "both parents are called reference here, but the reads fail slivar's de novo test " \
                              "(#{DenovoGateRunAnnotator::TEST_WORDS}), so the de novo occurrence is not established " \
                              "and ClinGen's de novo recommendation awards no points"
      return nil
    end
    unless payload.key?("phenotype_match") || self.class.exomiser_pp4(payload)
      @not_evaluated["PS2"] = "de novo, with both parents called reference at this position, but no phenotype " \
                              "was recorded for this patient: PS2 is de novo in a patient with the disease, " \
                              "so it is not counted"
      return nil
    end

    confirmed = parentage_confirmed?
    code = confirmed ? "PS2" : "PM6"
    fit, fit_why = de_novo_fit
    points = DE_NOVO_POINTS.fetch(fit)[confirmed ? 0 : 1]
    parentage = confirmed ? "parental relationships confirmed by the family check" \
                          : "parental relationships not confirmed (the family check did not run or did not judge both)"
    reasons = [ "de novo, with both parents called reference at this position", parentage,
                "phenotype #{DE_NOVO_FIT_WORDS.fetch(fit)} (#{fit_why}): #{points} point(s)" ]
    strength = DE_NOVO_STRENGTHS.find { |minimum, _| points >= minimum }&.last
    if strength && recessive_only_without_second_hit?
      strength = STRENGTHS[STRENGTHS.index(strength) + 1]
      reasons << "one level lower: #{gene_label} is known only for recessive disease and no second variant is found"
    end
    unless strength
      @not_evaluated[code] = "#{reasons.join('; ')}, below the 0.5 that supporting needs under ClinGen's de novo recommendation"
      return nil
    end
    criterion(code, strength, "#{reasons.join('; ')} — #{strength.to_s.tr('_', ' ')} under ClinGen's de novo recommendation")
  end

  # The phenotype half of the de novo points. Exomiser's PP4 grade decides where
  # Exomiser classified the variant, read as PP4 is (strong or stronger: highly
  # specific; moderate: consistent; supporting: consistent but heterogeneous;
  # classified without PP4: not consistent). Otherwise the in-house match: no
  # overlap is not consistent; a narrowest matched term annotated to at most
  # `de_novo_specific_genes` genes is highly specific, to at most
  # `pp4_max_genes_per_term` consistent, and anything broader heterogeneous.
  def de_novo_fit
    if (exomiser = self.class.exomiser_pp4(payload))
      strength, why = exomiser
      return [ :inconsistent, why ] unless strength

      fit = { very_strong: :specific, strong: :specific, moderate: :consistent, supporting: :heterogeneous }.fetch(strength)
      return [ fit, why ]
    end

    match = payload["phenotype_match"]
    return [ :inconsistent, "it overlaps nothing #{gene_label} is annotated to cause" ] if match.blank?

    spread = match["min_genes_per_term"]
    named = Array(match["names"]).first(3).join(", ").presence || Array(match["terms"]).first(3).join(", ")
    why = "#{named}, whose narrowest matched term is annotated to #{spread || 'an unknown number of'} gene(s)"
    return [ :specific, why ] if spread && spread <= @t[:de_novo_specific_genes]
    return [ :consistent, why ] if spread && spread <= @t[:pp4_max_genes_per_term]

    [ :heterogeneous, why ]
  end

  def parentage_confirmed?
    (%w[father mother] - Array(@family&.dig("parentage", "confirmed"))).empty?
  end

  def recessive_only_without_second_hit?
    gene_modes == Set[:recessive] && Array(@family&.dig("partners")).empty?
  end

  # PS1: the same amino acid change as an established pathogenic variant.
  #
  # "Regardless of nucleotide change" is the point — a different codon reaching the
  # same substitution inherits the evidence. Which is also why the allele's *own*
  # ClinVar record is excluded upstream: if the matching variation is this variant,
  # the evidence is ClinVar's classification of it, which PP5 already reads, and
  # counting it here would assert two criteria from one fact.
  #
  # ACMG's caveat, which this cannot check: beware a change whose real effect is on
  # splicing rather than on the protein. Two variants reaching the same residue can
  # differ entirely in what they do to the transcript.
  def ps1
    residue = payload["clinvar_residue"]
    if residue.blank?
      @not_evaluated["PS1"] = clinvar_residue_gap
      return nil
    end
    unless missense_change?
      @not_evaluated["PS1"] = not_a_missense_change("PS1")
      return nil
    end

    known = credible(residue["same_change"])
    if known.empty?
      @not_evaluated["PS1"] = "no other variant producing #{change_label} is classified " \
                              "pathogenic in ClinVar at #{star_bar}"
      return nil
    end

    criterion("PS1", :strong,
              "#{change_label} is already classified #{known.first['significance']} in " \
              "ClinVar as variation #{known.first['variation_id']}" \
              "#{transcript_caveat(residue)}. Whether either change acts through " \
              "splicing rather than through the protein is not checked")
  end

  # PM5: a *different* pathogenic missense at the same residue.
  #
  # Withheld when PS1 fired, because ACMG makes them alternatives — the same
  # residue cannot supply both "this exact change is known" and "a novel change
  # here", and stacking strong on moderate from one lookup would double-count.
  def pm5
    residue = payload["clinvar_residue"]
    if residue.blank?
      @not_evaluated["PM5"] = clinvar_residue_gap
      return nil
    end
    unless missense_change?
      @not_evaluated["PM5"] = not_a_missense_change("PM5")
      return nil
    end
    if credible(residue["same_change"]).any?
      @not_evaluated["PM5"] = "the same change is already known pathogenic, which is PS1 — " \
                              "PM5 is for a novel change at a residue where a different one is"
      return nil
    end

    others = credible(residue["other_changes"])
    if others.empty?
      @not_evaluated["PM5"] = "no pathogenic missense change is reported at residue " \
                              "#{payload['protein_position']} of #{gene_label} at #{star_bar}"
      return nil
    end

    criterion("PM5", :moderate,
              "a different missense change at residue #{payload['protein_position']} of " \
              "#{gene_label} — #{others.first['change']} — is classified " \
              "#{others.first['significance']} in ClinVar" \
              "#{transcript_caveat(residue)}. Whether either change acts through " \
              "splicing rather than through the protein is not checked")
  end

  # PM1: a critical, well-established functional domain.
  #
  # ACMG states the criterion as "located in a mutational hot spot **and/or**
  # critical and well-established functional domain … without benign variation".
  # This implements the second half only, and the distinction is not academic —
  # checked against the two variants the NeWGS paper assigns PM1 to, SCN2A
  # p.Asn883His lands in a named transmembrane helix and PPP2R5D p.Glu198Lys lands
  # in no UniProt feature of any kind. The second is a hot spot, which needs
  # protein-keyed ClinVar (tracker E4) and is not what this reads.
  #
  # "Without benign variation" is likewise unchecked, for the same missing index.
  # So this asserts a domain match and says so, the way PP2 says what it stands in
  # for, rather than claiming the whole criterion.
  #
  # Three states again. The key is absent when no residue could be resolved — a
  # non-coding variant, or a run where the stage never ran. Present-and-empty
  # means the residue was checked and sits in nothing.
  def pm1
    # A residue in a hot spot or an active site says something about a change of
    # that residue, and nothing about a synonymous change, a stop or a frameshift
    # that happens to sit there; neither route checked, so either could fire on
    # any coding change with a position. Truncations are PVS1's question.
    if payload["protein_position"].present? && !residue_substituted?
      @not_evaluated["PM1"] = not_a_missense_change("PM1")
      return nil
    end

    # Two independent routes, and ACMG states them as one criterion joined by
    # "and/or": a mutational hot spot, or a critical well-established functional
    # domain. E5 could only answer the second; E4's residue index answers the
    # first, which is where the paper's PPP2R5D p.Glu198Lys PM1 comes from — that
    # residue is in no UniProt feature of any kind.
    hotspot = pm1_hot_spot
    return hotspot if hotspot

    pm1_functional_site
  end

  # The hot-spot half: several pathogenic changes at this residue and no benign
  # variation, which is ACMG's own "without benign variation" clause read as a
  # test rather than as a caveat.
  #
  # Stands down when PS1 or PM5 already fired. A residue with a known pathogenic
  # substitution is one fact, and spending it on a strong criterion and then again
  # on a moderate one is double-counting — which is why the criteria are evaluated
  # in a fixed order.
  def pm1_hot_spot
    residue = payload["clinvar_residue"]
    return nil if residue.blank?

    window = residue["window"].to_i
    pathogenic = residue["pathogenic_in_window"].to_i
    benign = residue["benign_in_window"].to_i
    return nil if pathogenic < @t[:pm1_hotspot_pathogenic]

    if benign.positive?
      @not_evaluated["PM1"] = "residues #{payload['protein_position'].to_i - window}–" \
                              "#{payload['protein_position'].to_i + window} of #{gene_label} carry " \
                              "#{pathogenic} pathogenic change(s) in ClinVar but also #{benign} " \
                              "benign, so this is not the hot spot \"without benign variation\" " \
                              "that PM1 asks for"
      return nil
    end
    if @fired.include?("PS1") || @fired.include?("PM5")
      @not_evaluated["PM1"] = "the pathogenic changes at this residue are already counted " \
                              "as #{@fired.include?('PS1') ? 'PS1' : 'PM5'}; PM1 would spend " \
                              "the same evidence twice"
      return nil
    end

    criterion("PM1", :moderate,
              "residue #{payload['protein_position']} of #{gene_label} sits in a mutational hot " \
              "spot — #{pathogenic} pathogenic change(s) within #{window} residues in ClinVar " \
              "and no benign variation there#{transcript_caveat(residue)}. The window and the " \
              "count were calibrated on ten published cases, not validated on a held-out set")
  end

  # The functional-site half. Deliberately narrow: see ProteinFeature's own note
  # for the measurement that narrowed it.
  def pm1_functional_site
    unless payload.key?("protein_features")
      @not_evaluated["PM1"] ||= "no protein residue could be resolved for this variant" \
                                "#{payload['effect'].present? ? '' : ' — it is not a coding change'}"
      return nil
    end

    features = Array(payload["protein_features"])
    if features.empty?
      @not_evaluated["PM1"] ||= "residue #{payload['protein_position']} of #{gene_label} is in " \
                                "no annotated domain, transmembrane helix, motif or active site, " \
                                "and ClinVar reports no cluster of pathogenic changes there"
      return nil
    end

    # Being *in* a domain is not PM1, and this is the measurement that says so. On
    # the ten SNVs the NeWGS paper published, asserting on any annotated feature
    # fired PM1 five times where the curators assigned it twice — over-calling an
    # EGF-like repeat in STAB2, a PKD domain in SORCS2, a calponin-homology domain
    # in DST and an NLS motif in CFL2. At moderate strength that carries SORCS2
    # from VUS to likely pathogenic on a candidate gene, and it still does when
    # downgraded to supporting.
    #
    # An active or binding site is a single residue annotated *because* of its
    # mechanism, which is the thing ACMG's own example names. Everything else is
    # recorded for a reviewer and not asserted.
    assertable = features.select { |f| f["assertable"] }
    if assertable.empty?
      seen = features.max_by { |f| f["specific"] ? 1 : 0 }
      @not_evaluated["PM1"] ||=
        "residue #{payload['protein_position']} of #{gene_label} is in " \
        "#{seen['describe']}, but domain membership alone is not PM1 — the criterion " \
        "also needs the hot-spot half, and ClinVar reports no cluster of pathogenic " \
        "changes at this residue"
      return nil
    end

    named = assertable.first(2).map { |f| f["describe"] }.join(" and ")
    criterion("PM1", :moderate,
              "residue #{payload['protein_position']} of #{gene_label} is an annotated " \
              "#{named} (UniProt) — the kind of site ACMG's own example names. This route " \
              "does not test the \"without benign variation\" clause, which only the " \
              "hot-spot reading can; and the match is against the gene's canonical " \
              "isoform, #{residue_numbering_note}")
  end

  def residue_numbering_note
    transcript = payload["protein_transcript"]
    if payload["protein_transcript_basis"] == "MANE Select" && transcript.present?
      "and the residue is numbered on MANE Select (#{transcript}), which UniProt's " \
        "canonical isoform usually but not always matches"
    else
      "so a residue numbered from another transcript may not correspond"
    end
  end

  # PM2, at supporting strength per ClinGen SVI.
  #
  # Requires the frequency fields to have been looked up. An absent gnomAD payload
  # because the source did not run looks identical to "not in gnomAD" if you only
  # test for nil, and treating the first as rarity would assert PM2 on every
  # variant in the genome.
  def pm2
    # A homozygote count is a diploid idea and chrM has no zygosity, so the
    # homozygote gate below would read a missing nuclear field as "no homozygotes"
    # and quietly treat that as supporting evidence. Heteroplasmy is what stands
    # in, and it is already in the carrier frequency.
    return pm2_mitochondrial if mitochondrial?

    unless frequency_evaluated?
      @not_evaluated["PM2"] = "gnomAD was not queried for this allele"
      return nil
    end

    homozygotes = (number("gnomad_exome_nhomalt") || 0) + (number("gnomad_genome_nhomalt") || 0)
    if homozygotes.positive?
      @not_evaluated["PM2"] = "#{homozygotes.to_i} homozygote(s) reported in gnomAD"
      return nil
    end
    panel = panel_cut_offs?("PM2") ? panel_rare(@rules.cut_offs("PM2")) : nil
    return nil if panel == false
    return nil if panel.nil? && max_af && max_af >= @t[:pm2_af]

    if intragenic_copy_number? && (sighting = structural_population_sighting)
      @not_evaluated["PM2"] = sighting
      return nil
    end

    # PM2 asks whether the allele is rare in the population. Absence from gnomAD
    # answers that only where gnomAD could see the site. Inside a segmental
    # duplication or a tandem repeat, reads from a paralogous copy pile onto one
    # locus and no caller — gnomAD's included — establishes absence; "not
    # observed" then records the region rather than the allele.
    #
    # This is the rule `frequency_evaluated?` already applies, one step further
    # out, and on real data it is the whole shortlist. On HG002's CMRG benchmark
    # 42 of 43 ACMG-scored alleles sat inside all three context flags — 41 of them
    # in the MUC1 VNTR, a coding minisatellite no short-read pipeline genotypes —
    # and every one carried PM2 on absence nobody could have observed. One real
    # candidate was ranked below forty-two of them.
    #
    # Withheld rather than caveated, which is what separates it from the AC0 case
    # below: an AC0 site was sequenced and genotyped badly, and gnomAD's own AC of
    # zero still bounds the frequency from above. An unmappable region gives no
    # bound at all.
    # No `context_evaluated?` guard, and deliberately: the context source writes a
    # flag only where an interval overlapped, so a flag reading true is itself
    # proof the source ran. Requiring both would be a condition no payload can
    # fail — dead code a break test cannot kill, which is worse than no guard.
    if low_mappability?
      @not_evaluated["PM2"] = "in #{mappability_label}, where #{PM2_UNMAPPABLE}"
      return nil
    end

    # The exact measurement of the same worry (E6). The mappability tracks say
    # whether anyone could align reads here; gnomAD's all-sites allele number says
    # how many of *its own* samples it actually genotyped. A site the callset
    # barely covered reports AF 0 because almost nobody was called there, not
    # because the allele is rare — and unlike the AC0 case below there is no
    # bound to salvage, because the denominator itself is the problem.
    #
    # Checked after mappability, not instead of it: they disagree usefully. A site
    # can be perfectly mappable and still poorly covered by one capture kit.
    if payload["gnomad_site_well_covered"] == false
      @not_evaluated["PM2"] = poor_coverage_reason
      return nil
    end

    # A site gnomAD rejected still supports rarity — it is the best read
    # available — but the reason has to say so. An AC0 site reports AF=0 because
    # no sample was confidently genotyped there, which is not the same claim as
    # "absent from 800,000 people", and a reviewer weighing PM2 needs to know
    # which of the two they are looking at.
    caveat = gnomad_filter_caveat
    absent = "absent from gnomAD exomes and genomes"
    absent += " and from the structural-variant population catalogs" if intragenic_copy_number?
    if panel
      return criterion("PM2", panel[:strength], "#{panel[:why]}, no homozygotes#{caveat}")
    end

    criterion("PM2", :supporting,
              (max_af ? "#{frequency_label} allele frequency #{format('%.3g', max_af)}, below " \
                        "#{@t[:pm2_af]}, no homozygotes"
                      : absent) + caveat.to_s)
  end

  # Why an intragenic copy-number call is not absent from controls, or nil.
  # gnomAD-SV's allele frequency is already in max_af. DGV and DECIPHER state
  # carrier frequencies, or nothing at all for a study too small to have a
  # denominator, so a match there at or above the PM2 bar, or with no frequency,
  # still means the event has been seen in people not selected for disease.
  SV_COHORTS = {
    "gnomad_sv" => "gnomAD-SV", "gnomad_exome_cnv" => "gnomAD exome CNVs",
    "dgv_variants" => "DGV", "dgv_gold" => "DGV's gold standard",
    "decipher_population_cnv" => "DECIPHER's population CNVs"
  }.freeze

  def structural_population_sighting
    matches = payload["cnv_population_matches"].to_i
    return nil unless matches.positive?

    frequency = number("cnv_population_frequency")
    return nil if frequency && frequency < @t[:pm2_af]

    if frequency
      source = string("cnv_population_frequency_source")
      "#{SV_COHORTS.fetch(source, source || 'a structural-variant cohort')} reports " \
        "this event at #{format('%.3g', frequency)}, not below #{@t[:pm2_af]}"
    else
      "matched #{matches} record(s) in structural-variant population catalogs that state " \
        "no frequency, so absence from controls cannot be claimed"
    end
  end

  # PM2 on chrM, where "rare" means something different.
  #
  # The nuclear rule gates on a homozygote count and on mappability, and neither
  # transfers: a mitochondrial genome has no zygosity to be homozygous for, and the
  # UCSC context tracks say nothing about chrM. What does transfer is the carrier
  # frequency, which gnomAD reports as two disjoint groups — homoplasmic and
  # heteroplasmic — summed by the source into one number.
  def pm2_mitochondrial
    carrier = number("gnomad_mito_af_carrier")
    if carrier.nil?
      @not_evaluated["PM2"] = "gnomAD's mitochondrial catalog has no record of this " \
                              "chrM variant, and the nuclear catalogs do not cover chrM"
      return nil
    end
    return nil if carrier >= @t[:pm2_af]

    criterion("PM2", :supporting,
              "carried by #{format('%.3g', carrier)} of gnomAD's mitochondrial genomes " \
              "(homoplasmic and heteroplasmic together), below #{@t[:pm2_af]}. " \
              "Homozygosity is not a mitochondrial idea, so the nuclear rule's " \
              "no-reported-homozygotes clause is not applied here")
  end

  # PM4: protein length change from an in-frame indel or a stop-loss.  # PM4: protein length change from an in-frame indel or a stop-loss.
  #
  # ACMG excludes in-frame indels in repeat regions, and that exclusion is BP3.
  # The two are mutually exclusive by construction here: an in-frame indel inside
  # a tandem or low-complexity repeat gets BP3 and not PM4, so the same fact
  # cannot be counted on both sides of the ledger.
  def pm4
    return nil unless INFRAME_EFFECTS.include?(effect) || STOPLOSS_EFFECTS.include?(effect)
    return nil if in_repeat?

    criterion("PM4", :moderate, "#{effect} changes protein length in #{gene_label}")
  end

  # BP3: in-frame indel in a repetitive region of no known function.
  #
  # "Of no known function" is the half this cannot judge, so the reason names the
  # repeat rather than claiming the region is functionless.
  def bp3
    unless context_evaluated?
      @not_evaluated["BP3"] = "repeat annotation was not queried for this allele"
      return nil
    end
    return nil unless INFRAME_EFFECTS.include?(effect)
    return nil unless in_repeat?

    criterion("BP3", :supporting,
              "in-frame indel inside #{repeat_label}; function of the repeat not assessed")
  end

  # PP2: missense in a gene where missense is a plausible mechanism. Approximated
  # by gnomAD's missense z-score, which measures depletion of missense variation in
  # the population rather than the benign-variation rate ACMG describes.
  def pp2
    return nil unless MISSENSE_EFFECTS.include?(effect)

    mis_z = number("gnomad_constraint_mis_z")
    return nil unless mis_z && mis_z >= @t[:mis_z_constrained]

    criterion("PP2", :supporting,
              "missense in #{gene_label}, which is missense-constrained in gnomAD " \
              "(z #{format('%.2f', mis_z)}) — approximates the curated judgement ACMG asks for")
  end

  # PP3 is one criterion whether the computational evidence is about the
  # protein or about splicing, so a variant both read as damaging carries it
  # once, with both reasons, at the stronger of the two strengths.
  #
  # The protein half is one calibrated tool on a missense change
  # (missense_call). Since 2 December 2026 it replaces a vote of eleven
  # predictors at supporting strength, which ClinGen's calibration found less
  # reliable than one calibrated tool: on the Evidence Repository's 13,122
  # curations, PP3 precision against the panels rose from 63.9% to 81.9% at the
  # same recall. The other predictors stay on the evidence panel, uncounted.
  #
  # PM1 and PP3 together are held to strong (Pejaver et al. 2022), so beside PM1
  # PP3 is at most moderate.
  def pp3
    protein = missense_call(:pathogenic)
    splicing = splice_score && splice_score >= @t[:spliceai_pathogenic]
    return nil unless protein || splicing

    strength = protein ? protein.first : :supporting
    why = []
    why << protein.last if protein
    why << splice_why("predicts a splicing change", ">=", @t[:spliceai_pathogenic]) if splicing
    if @fired.include?("PM1") && STRENGTHS.index(strength) < STRENGTHS.index(:moderate)
      strength = :moderate
      why << "held at moderate beside PM1, since ClinGen limits PM1 and PP3 together to strong"
    end
    criterion("PP3", strength, why.join("; "))
  end

  # [strength, sentence] from the calibrated missense tool, in one direction, or
  # nil: not a missense change, no score, or a score in the indeterminate range
  # between the two directions' supporting bounds.
  def missense_call(direction)
    return nil unless MISSENSE_EFFECTS.include?(effect)

    tool = MISSENSE_CALIBRATIONS.fetch(@t[:missense_predictor].to_s)
    value = number(tool[:key])
    return nil if value.nil?

    cut, strength = if direction == :pathogenic
      tool[:pathogenic].find { |bound, _| value >= bound }
    else
      tool[:benign].find { |bound, _| value <= bound }
    end
    return nil unless strength

    held = STRENGTHS.index(strength) < STRENGTHS.index(COMPUTATIONAL_CEILING) ? COMPUTATIONAL_CEILING : strength
    why = "#{tool[:name]} #{format('%.3f', value)} #{direction == :pathogenic ? '>=' : '<='} #{cut}: " \
          "#{strength.to_s.tr('_', ' ')} in ClinGen's calibration (#{tool[:source]})"
    why += ", held at #{held}" if held != strength
    [ held, why ]
  end

  # SpliceAI's maximum delta score where it was looked up and answered. nil when
  # the source did not run, or ran and has no precomputed score for this allele
  # (outside every gene, or an indel longer than four bases).
  def splice_score = number("spliceai_ds_max")

  def splice_evaluated? = payload.key?("spliceai_ds_max") || payload["spliceai_evaluated"] == true

  def splice_why(verdict, comparison, threshold)
    gene = string("spliceai_gene")
    "SpliceAI delta #{format('%.2f', splice_score)}#{" in #{gene}" if gene} #{verdict} " \
      "(#{comparison} #{threshold}, ClinGen's calibration, Walker et al. 2023)"
  end

  # Variants whose only plausible effect is on splicing, which is where SpliceAI
  # alone can stand behind BP4: a splice-region change PVS1 does not cover, an
  # intronic change, a synonymous one (which BP7 reads instead).
  def splicing_only_variant?
    regions = typeseq.to_s.split(";")
    (regions.include?("splicing") && !NULL_EFFECTS.include?(effect) && !MISSENSE_EFFECTS.include?(effect)) ||
      regions == [ "intronic" ]
  end

  # PP5, kept despite ClinGen having deprecated it, because the workflow this
  # pipeline was built to reproduce uses it and journals still see it. The stars
  # requirement is what stops a lone unreviewed submission from carrying it.
  def pp5
    significance = clinvar_significance
    unless significance
      @not_evaluated["PP5"] = "no ClinVar record for this allele"
      return nil
    end
    side = clinvar_side(significance)
    unless side == :pathogenic
      @not_evaluated["PP5"] = clinvar_side_refusal(significance, side)
      return nil
    end

    stars = number("clinvar_review_stars")
    if stars.nil? || stars < @t[:clinvar_min_stars]
      @not_evaluated["PP5"] = "ClinVar reports #{significance} but at #{stars.to_i} review " \
                              "star(s), below the #{@t[:clinvar_min_stars]}-star bar for a reputable source"
      return nil
    end

    # Where ClinvarEvidenceRunAnnotator has run, the submissions behind the aggregate
    # are held to the same bar as the aggregate itself. Where it has not, `submissions`
    # is nil and PP5 behaves exactly as it did before — the stage being absent must
    # not silently tighten or loosen a criterion.
    submissions = payload["clinvar_submissions"]
    if submissions && (refusal = submission_quality_refusal(submissions, significance, stars))
      @not_evaluated["PP5"] = refusal
      return nil
    end

    criterion("PP5", :supporting,
              "ClinVar reports #{significance} at #{stars.to_i} review star(s)" \
              "#{submission_provenance(submissions)}" \
              " (note: ClinGen SVI has deprecated PP5)")
  end

  # BP6, PP5's mirror, and kept for the same reason: the workflow this reproduces
  # uses both, and ClinGen SVI deprecated both together. Asserting one without the
  # other let ClinVar's pathogenic calls count while its benign ones were never
  # read, so a splice-region change ClinVar calls likely benign surfaced as a VUS
  # on the strength of pLI alone. The same review bar and the same submission
  # checks apply on this side.
  def bp6
    significance = clinvar_significance
    unless significance
      @not_evaluated["BP6"] = "no ClinVar record for this allele"
      return nil
    end
    side = clinvar_side(significance)
    unless side == :benign
      @not_evaluated["BP6"] = clinvar_side_refusal(significance, side)
      return nil
    end

    stars = number("clinvar_review_stars")
    if stars.nil? || stars < @t[:clinvar_min_stars]
      @not_evaluated["BP6"] = "ClinVar reports #{significance} but at #{stars.to_i} review " \
                              "star(s), below the #{@t[:clinvar_min_stars]}-star bar for a reputable source"
      return nil
    end

    submissions = payload["clinvar_submissions"]
    if submissions && (refusal = submission_quality_refusal(submissions, significance, stars))
      @not_evaluated["BP6"] = refusal
      return nil
    end

    criterion("BP6", :supporting,
              "ClinVar reports #{significance} at #{stars.to_i} review star(s)" \
              "#{submission_provenance(submissions)}" \
              " (note: ClinGen SVI has deprecated BP6)")
  end

  def clinvar_significance
    string("clinvar_germline_classification") || string("clinvar_clnsig")
  end

  # Which side of the five tiers ClinVar's aggregate lands on. "Conflicting" is its
  # own answer, and so is a record naming both sides, which ClinVar writes when
  # submitters disagree but the aggregate was not relabelled.
  def clinvar_side(significance)
    text = significance.to_s.downcase
    pathogenic = text.include?("pathogenic")
    benign = text.include?("benign")
    return :conflicting if text.include?("conflicting") || (pathogenic && benign)
    return :pathogenic if pathogenic
    return :benign if benign

    :other
  end

  # Said rather than left silent, so a reader of PP5 can tell "ClinVar disagrees"
  # from "ClinVar was not asked" (the first honesty rule).
  def clinvar_side_refusal(significance, side)
    case side
    when :pathogenic then "ClinVar reports #{significance}, the pathogenic side, which PP5 reads"
    when :benign then "ClinVar reports #{significance}, the benign side, which BP6 reads"
    when :conflicting then "ClinVar's submitters conflict (#{significance}), so it is no " \
                           "reputable source in either direction"
    else "ClinVar reports #{significance}, neither pathogenic nor benign"
    end
  end

  SUGGESTED_SIDE = {
    "pathogenic" => :pathogenic, "likely_pathogenic" => :pathogenic,
    "benign" => :benign, "likely_benign" => :benign
  }.freeze

  # The suggestion beside ClinVar's own call, so the table can say when they part.
  # Only where ClinVar takes a side at the review bar PP5 and BP6 use: a lone
  # unreviewed submission is not a call worth flagging a disagreement with. Recorded
  # whether or not they agree, so "agrees" is a stated fact and not an absence.
  def clinvar_comparison(classification)
    significance = clinvar_significance
    return nil if significance.nil? || classification.nil?

    side = clinvar_side(significance)
    return nil unless %i[pathogenic benign].include?(side)

    stars = number("clinvar_review_stars")
    return nil if stars.nil? || stars < @t[:clinvar_min_stars]

    suggested = SUGGESTED_SIDE.fetch(classification.to_s, :uncertain)
    {
      "clinvar" => significance.tr("_", " "), "stars" => stars.to_i,
      "clinvar_side" => side.to_s, "suggested_side" => suggested.to_s,
      "agrees" => side == suggested
    }
  end

  # Two things the star rating cannot express, both of which change whether the
  # aggregate is a reputable source in PP5's sense.
  def submission_quality_refusal(submissions, significance, stars)
    if submissions["conflict"] == "medically_significant"
      classifications = Array(submissions["classifications"]).map { |name, n| "#{name}×#{n}" }
      return "ClinVar aggregates to #{significance}, but its contributing submissions span " \
             "pathogenic and benign (#{classifications.join(', ')})"
    end

    methods = submissions["methods"] || {}
    return nil if methods.empty?

    clinical = methods.sum { |method, count| CLINICAL_METHODS.include?(method) ? count : 0 }
    return nil if clinical.positive?

    "ClinVar reports #{significance} at #{stars.to_i} review star(s), but no contributing " \
      "submission comes from clinical testing or curation (#{methods.keys.join(', ')})"
  end

  def submission_provenance(submissions)
    submitters = number("clinvar_number_submitters")
    return submitters ? " from #{submitters.to_i} submitters" : "" if submissions.nil?

    contributing = submissions["contributing"] || submissions["total"]
    methods = Array(submissions["methods"]).map { |method, count| "#{count} #{method}" }
    " from #{contributing} contributing submission(s)#{" — #{methods.join(', ')}" if methods.any?}"
  end

  # --- benign criteria -----------------------------------------------------

  # The only gnomAD filter that can make a variant look commoner than it is.
  #
  # Measured over gnomAD v4.1.1 genomes (chr22 whole, chr1 and chr7 first 25 Mb),
  # as the share of sites above 5% AF:
  #
  #   PASS              1.59 - 1.60 %
  #   AS_VQSR           1.26 - 1.48 %      the same distribution as PASS
  #   anything AC0      0.00 %             all four AC0 combinations, every contig
  #   InbreedingCoeff  99.2 - 99.8 %       ~62x the PASS base rate
  #
  # That ordering is mechanical rather than incidental. AC0 means every genotype
  # at the site failed QC, so AC is zero and the frequency cannot be high — an
  # AC0 site can understate commonness but never overstate it. AS_VQSR is the
  # caller's confidence in the site, and in gnomAD's own data it is uncorrelated
  # with frequency: indels in tandem repeats fail VQSR whether they are carried
  # by three people or fifty thousand. InbreedingCoeff is the one that lies in
  # the dangerous direction — it flags an excess of heterozygotes, the signature
  # of two paralogous regions collapsing onto one so that everybody looks like a
  # carrier. That variant is common in the alignment, not in the population.
  #
  # So this list is deliberately short. Withholding BA1 from every non-PASS site
  # would take the benign call away from roughly 16,000 genuinely common variants
  # on chr22 alone and push them onto a reviewer's shortlist as VUS.
  FREQUENCY_INFLATING_FILTERS = %w[InbreedingCoeff].freeze

  # The benign criteria are where an unreliable frequency does real damage.
  #
  # Overstating rarity costs a reviewer some time. Understating it calls a
  # pathogenic variant benign and takes it off the list entirely, and BA1 is
  # stand-alone — one criterion, no combining required. So a frequency drawn
  # from a dataset whose FILTER can inflate it does not get to do that, and the
  # refusal is recorded rather than silent.
  def ba1
    return panel_frequency_criterion("BA1") if panel_cut_offs?("BA1")
    return nil unless frequency_evaluated? && max_af && max_af > @t[:ba1_af]
    return nil unless gnomad_frequency_trustworthy?("BA1", max_af_dataset)

    criterion("BA1", :very_strong,
              "#{frequency_label} allele frequency #{format('%.3g', max_af)} exceeds #{@t[:ba1_af]}")
  end

  def bs1
    return panel_frequency_criterion("BS1") if panel_cut_offs?("BS1")
    return nil unless frequency_evaluated? && max_af
    return nil if max_af > @t[:ba1_af]        # BA1 already covers it
    return nil unless max_af > @t[:bs1_af]
    return nil unless gnomad_frequency_trustworthy?("BS1", max_af_dataset)

    criterion("BS1", :strong,
              "#{frequency_label} allele frequency #{format('%.3g', max_af)} exceeds #{@t[:bs1_af]}, " \
              "higher than expected for a rare disease allele")
  end

  def bs2
    # Counted per dataset so a suspect one can be dropped without discarding the
    # other's homozygotes, the same reason max_af carries its dataset.
    homozygotes = %w[exome genome].sum do |dataset|
      next 0 unless gnomad_frequency_trustworthy?("BS2", dataset)

      number("gnomad_#{dataset}_nhomalt") || 0
    end
    return nil unless homozygotes >= @t[:bs2_nhomalt]

    @not_evaluated.delete("BS2")

    criterion("BS2", :strong,
              "#{homozygotes.to_i} homozygotes in gnomAD, a population not selected for " \
              "disease — approximates the healthy-adult observation ACMG describes")
  end

  # A splicing change SpliceAI predicts withholds BP4 whatever the protein
  # predictors say: "no impact on the protein" is not "no impact".
  def bp4
    if splice_score && splice_score >= @t[:spliceai_pathogenic]
      @not_evaluated["BP4"] = splice_why("predicts a splicing change, so the variant is not without " \
                                         "predicted impact", ">=", @t[:spliceai_pathogenic])
      return nil
    end

    if MISSENSE_EFFECTS.include?(effect)
      call = missense_call(:benign)
      return call && criterion("BP4", *call)
    end

    return nil unless splicing_only_variant? && !SYNONYMOUS_EFFECTS.include?(effect)
    unless splice_score
      @not_evaluated["BP4"] = splice_evaluated? ? "SpliceAI has no precomputed score for this allele" \
                                                : "no splicing predictor was run for this allele"
      return nil
    end
    return nil unless splice_score <= @t[:spliceai_benign]

    criterion("BP4", :supporting, splice_why("predicts no splicing change", "<=", @t[:spliceai_benign]))
  end

  # BP7: a synonymous change with no splice signal and no conservation. All three
  # halves are required; a synonymous variant at a conserved position is exactly
  # the class the cascade's third pass exists to surface.
  #
  # Where SpliceAI answered, it is the splice-signal half: a synonymous change in
  # the splice region qualifies at a delta of 0.1 or less, and none qualifies
  # above it. Without it, a change in the splice region is left alone, as before.
  def bp7
    return nil unless SYNONYMOUS_EFFECTS.include?(effect)

    splice = if splice_score
      return nil if splice_score > @t[:spliceai_benign]

      splice_why("predicts no splicing change", "<=", @t[:spliceai_benign])
    else
      return nil if typeseq.to_s.include?("splicing")

      distance = number("distance_splice_junction")
      return nil if distance && distance <= 2

      "not at a splice site"
    end

    phylop = number("phylop100way")
    return nil if phylop.nil? || phylop > @t[:phylop_unconserved]

    criterion("BP7", :supporting,
              "synonymous, #{splice}, and not conserved (phyloP #{format('%.2f', phylop)})")
  end

  # PP4 as Exomiser assigned it, for a variant Exomiser ranked and classified:
  # [strength, why], or nil when Exomiser made no ACMG call for this variant.
  #
  # Exomiser's ACMG module weighs the patient's terms against the diseases known
  # for the gene, which is the specificity PP4 asks about, and grades it
  # (PP4_Supporting, PP4_Moderate, PP4_Strong). That grade is taken as given:
  # the user chose Exomiser's reading over the in-house match (2026-11-16), and
  # a threshold set here would be the in-house judgement again. Where Exomiser
  # classified the variant without PP4, its answer is "not specific".
  EXOMISER_PP4 = /\APP4(?:_(Supporting|Moderate|Strong|VeryStrong))?\z/

  def self.exomiser_pp4(payload)
    return nil if payload["exomiser_acmg_classification"].blank?

    code = Array(payload["exomiser_acmg_evidence"]).grep(EXOMISER_PP4).first
    disease = payload["exomiser_disease"].is_a?(Hash) ? payload["exomiser_disease"] : {}
    named = [ disease["name"], disease["id"] ].compact.join(", ").presence || "the diseases known for the gene"
    score = Float(payload["exomiser_phenotype_score"], exception: false)
    reading = "phenotype score #{score ? format('%.3f', score) : 'not given'} against #{named}"
    return [ nil, "Exomiser classified this variant without PP4 (#{reading})" ] unless code

    strength = { nil => :supporting, "Supporting" => :supporting, "Moderate" => :moderate,
                 "Strong" => :strong, "VeryStrong" => :very_strong }.fetch(code[EXOMISER_PP4, 1])
    [ strength, "Exomiser assigned #{code}: #{reading}" ]
  end

  # PP4: the patient's phenotype is specific for this gene.
  #
  # Exomiser's call decides where it made one (AcmgEvidence.exomiser_pp4). The
  # rest of this method is the in-house reading, used for a variant Exomiser did
  # not rank or classify, and on a host that does not run Exomiser.
  #
  # Three answers, and the three-state distinction is the whole rule. The key is
  # absent when nobody recorded what the patient has — that is not "the phenotype
  # does not fit", it is nobody having asked, and reporting it as evidence either
  # way would be a fabrication. The key is present-and-null when the gene was
  # checked against the phenotype and did not overlap. And a match carries the
  # terms it matched on.
  #
  # Overlap alone does not fire it. ACMG asks for "highly specific for a disease
  # with a single genetic etiology" — a curator's judgement about how many things
  # could produce this presentation — so the most specific matched term has to be
  # annotated to at most `pp4_max_genes_per_term` genes. Like PP2, this
  # approximates a judgement rather than reproducing it, and says so.
  def pp4
    if (exomiser = self.class.exomiser_pp4(payload))
      strength, why = exomiser
      return criterion("PP4", strength, why) if strength

      @not_evaluated["PP4"] = why
      return nil
    end

    unless payload.key?("phenotype_match")
      @not_evaluated["PP4"] = "no phenotype recorded for this patient, so nothing "                               "can be said about whether #{gene_label} explains it"
      return nil
    end

    match = payload["phenotype_match"]
    if match.blank?
      @not_evaluated["PP4"] = "the patient's phenotype does not overlap what "                               "#{gene_label} is annotated to cause"
      return nil
    end

    spread = match["min_genes_per_term"]
    if spread.nil? || spread > @t[:pp4_max_genes_per_term]
      @not_evaluated["PP4"] = "the patient's phenotype overlaps #{gene_label}, but on "                               "terms too general to be specific for it" +
                              (spread ? " (the narrowest matched term is annotated to "                                         "#{spread} genes)" : "")
      return nil
    end

    named = Array(match["names"]).first(3).join(", ").presence || Array(match["terms"]).first(3).join(", ")
    criterion("PP4", :supporting,
              "the patient's phenotype matches #{gene_label} on #{named} "               "(#{spread} gene(s) carry the narrowest matched term#{match['direct'] ? '' : ', '               'reached by descending the ontology from a term that was recorded'}) — "               "approximates the specificity judgement ACMG asks a curator for")
  end

  # --- the family: PM3, BP2, PP1, BS4 -----------------------------------------

  # PM3: in trans with a pathogenic variant, for a recessive disorder.
  #
  # ClinGen SVI's points (v1.0): a second variant in confirmed trans that ClinVar
  # calls pathogenic is 1.0, likely pathogenic 0.5; a homozygote is 0.5. The
  # second variant's class is ClinVar's at the review bar PP5 uses, never this
  # suggester's, which could itself rest on PM3. Trans counts when the parents'
  # genotypes or read-backed phasing establish it; an unphased pair does not.
  def pm3
    return family_gap("PM3") unless @family

    modes = gene_modes
    unless modes.include?(:recessive)
      @not_evaluated["PM3"] = "PM3 is for recessive disorders, and #{modes_text(modes)}"
      return nil
    end

    points = 0.0
    reasons = []
    partners = Array(@family["partners"])
    trans = partners.select { |partner| trans_status?(partner["status"]) }
    best = trans.max_by { |partner| partner_points(partner) }
    if best && partner_points(best).positive?
      points += partner_points(best)
      how = best["status"] == RunVariant::COMP_HET_TRANS_CONFIRMED ? "by the parents' genotypes" : "by read-backed phasing"
      reasons << "in trans (#{how}) with a variant ClinVar reports #{best['clinvar']} at #{best['stars'].to_i} star(s)"
    end
    if @inheritance == RunVariant::HOM_RECESSIVE && !parent_problem
      points += 0.5
      reasons << "homozygous in the proband, from carrier parents"
    end

    if points.zero?
      @not_evaluated["PM3"] =
        if parent_problem && (@inheritance == RunVariant::HOM_RECESSIVE || partners.any?)
          "phase and parental origin rest on the declared parents, and the family check found that #{parent_problem}"
        elsif partners.any? { |partner| partner_points(partner).positive? }
          "a second variant in #{gene_label} is pathogenic in ClinVar, but which copies the two are on is not established"
        elsif partners.any?
          "the second variant in #{gene_label} is not pathogenic or likely pathogenic in ClinVar at " \
            "#{@t[:clinvar_min_stars]} star(s) or more"
        else
          "no second variant in #{gene_label} in trans with it, and it is not homozygous"
        end
      return nil
    end

    strength = PM3_STRENGTH.find { |minimum, _| points >= minimum }.last
    criterion("PM3", strength, "#{reasons.join('; ')}: #{points} point(s) under ClinGen SVI's PM3 scheme (v1.0), " \
                               "in #{gene_label}, recorded as recessive")
  end

  # BP2: in cis with a pathogenic variant (any mode of inheritance), or in trans
  # with one in a gene whose disorders are recorded as dominant only. ACMG asks
  # for a fully penetrant dominant disorder; penetrance is not checked, and the
  # evidence says so.
  def bp2
    return family_gap("BP2") unless @family

    cis = !parent_problem && Array(@family["cis_pathogenic"]).find { |other| partner_points(other).positive? }
    if cis
      return criterion("BP2", :supporting,
                       "in cis with a variant ClinVar reports #{cis['clinvar']} at #{cis['stars'].to_i} star(s): " \
                       "both inherited from the #{cis['parent']}")
    end

    modes = gene_modes
    trans = Array(@family["partners"]).select { |partner| trans_status?(partner["status"]) }
                                      .find { |partner| partner_points(partner).positive? }
    if trans && modes == Set[:dominant]
      return criterion("BP2", :supporting,
                       "in trans with a variant ClinVar reports #{trans['clinvar']}, in #{gene_label}, whose disorders " \
                       "are recorded as dominant only (whether they are fully penetrant is not checked)")
    end

    @not_evaluated["BP2"] = "no pathogenic variant in #{gene_label} in cis with it, nor in trans in a gene " \
                            "recorded as dominant only"
    nil
  end

  # PP1: carried by affected relatives. Each affected relative who carries it is
  # read as one informative meiosis, at Jarvik and Browning's counts (3, 5, 7).
  # That is an approximation: it leaves out unaffected relatives and the shape of
  # the pedigree, which a LOD score would weigh.
  def pp1
    return family_gap("PP1") unless @family

    relatives = checked_relatives
    carriers = Array(relatives["affected_carriers"])
    if Array(relatives["affected_noncarriers"]).any?
      @not_evaluated["PP1"] = "an affected relative does not carry it (BS4), so it does not co-segregate"
      return nil
    end
    if carriers.empty?
      @not_evaluated["PP1"] = relatives.values.flatten.empty? ? "no affected relative in this run, so co-segregation cannot be counted" \
                                                                  : "no affected relative is called carrying it"
      return nil
    end
    strength = PP1_STRENGTH.find { |minimum, _| carriers.size >= minimum }&.last
    unless strength
      @not_evaluated["PP1"] = "carried by #{carriers.size} affected relative(s) (#{carriers.join(', ')}); " \
                              "Jarvik and Browning (2016) ask for about 3 informative meioses for supporting evidence"
      return nil
    end
    criterion("PP1", strength, "carried by #{carriers.size} affected relatives (#{carriers.first(5).join(', ')}), read as " \
                               "informative meioses after Jarvik and Browning (2016); unaffected relatives are not weighed")
  end

  # BS4: an affected relative does not carry it. Only a confident reference call
  # counts (the depth and quality the de novo guard asks of a parent); a no-call
  # is not absence. A phenocopy looks the same, which ACMG warns of.
  def bs4
    return family_gap("BS4") unless @family

    relatives = checked_relatives
    absent = Array(relatives["affected_noncarriers"])
    if absent.empty?
      @not_evaluated["BS4"] = relatives.values.flatten.empty? ? "no affected relative in this run" \
                                                                : "every affected relative called here carries it"
      return nil
    end
    criterion("BS4", :strong, "absent from affected relative(s) #{absent.join(', ')}, called reference with depth and " \
                              "quality enough to count: lack of segregation (a phenocopy would look the same)")
  end

  def family_gap(code)
    @not_evaluated[code] = FAMILY_GAPS.fetch(code)
    nil
  end

  # What the family check (FamilyCheck, RunFamily's "parentage") found the
  # genotypes do not bear out. De novo, a parental origin and phase from the
  # parents all rest on the declared parents being the proband's; read-backed
  # phase does not, and stays.
  def parent_problem = Hash(@family&.dig("parentage", "parents")).values.first

  def trans_status?(status)
    return status == RunVariant::COMP_HET_TRANS_PHASED if parent_problem

    RunVariant::COMP_HET_TRANS.include?(status)
  end

  # The affected relatives, leaving out any the family check found are not
  # related to the proband as declared: their genotypes say nothing about
  # segregation in this family.
  def checked_relatives
    excluded = Hash(@family&.dig("parentage", "relatives")).keys
    (@family["relatives"] || {}).transform_values { |names| Array(names) - excluded }
  end

  # ClinVar's call on another variant, as ClinGen SVI's PM3 points: 1.0 for
  # pathogenic, 0.5 for likely pathogenic (and pathogenic/likely pathogenic), 0
  # below the review bar or off the pathogenic side.
  def partner_points(other)
    significance = other["clinvar"].to_s
    return 0.0 if significance.empty? || clinvar_side(significance) != :pathogenic
    return 0.0 if other["stars"].to_i < @t[:clinvar_min_stars]

    significance.downcase.include?("likely") ? 0.5 : 1.0
  end

  # The modes of inheritance the gene's curated disorders are recorded with,
  # across GenCC, ClinGen, G2P, CGD, HPO and, where it is loaded, OMIM:
  # :recessive and/or :dominant. X-linked hemizygous counts as recessive. OMIM
  # contributes only its confirmed gene-phenotype links (the loader leaves
  # `inheritance` blank on provisional, susceptibility and non-disease entries).
  def gene_modes
    texts = Hash(payload["gene_evidence"]).values.flat_map { |source| Array(source.is_a?(Hash) ? source["inheritance"] : nil) }
    texts.each_with_object(Set.new) do |text, modes|
      value = text.to_s.downcase
      modes << :recessive if value.include?("hemizygous") || value.match?(/recessive|biallelic|\bar\b/)
      # G2P's "monoallelic_X_hemizygous" is the X-linked recessive case, not dominant.
      modes << :dominant if value.match?(/dominant|\bad\b/) || (value.include?("monoallelic") && !value.include?("hemizygous"))
    end
  end

  def modes_text(modes)
    return "no mode of inheritance is recorded for #{gene_label}" if modes.empty?

    "#{gene_label}'s disorders are recorded as #{modes.to_a.sort.join(' and ')}"
  end

  # --- combining -----------------------------------------------------------

  # Richards et al. 2015, Table 5. The arithmetic moved to AcmgCombiner when the
  # reviewer's panel needed it too: a human confirms a subset of these codes, adds
  # ones this pipeline cannot compute, and the class that comes out has to be
  # produced by the same table as the one shown beside the suggestion. Two copies
  # would drift, and the drift would be invisible — both numbers look plausible.
  #
  # Strengths, not codes, are what crosses the boundary, so a PVS1 downgraded to
  # moderate here is counted as moderate there.
  def classify(pathogenic, benign)
    AcmgCombiner.classify(pathogenic: pathogenic.map(&:strength),
                          benign: benign.map(&:strength))
  end

  # --- computational predictors --------------------------------------------

  # Each entry is one "line of computational evidence": a lambda returning
  # :pathogenic, :benign, or nil when that predictor has nothing to say.
  #
  # These are correlated — several are meta-predictors trained partly on the
  # others — so counting them as independent overstates the evidence. ACMG treats
  # the whole set as one supporting-strength criterion for exactly that reason, and
  # so does this: agreement across lines decides whether PP3/BP4 fires at all, and
  # firing is worth one supporting point, never more.
  # --- payload readers ------------------------------------------------------

  def effect = string("effect")
  def typeseq = string("typeseq")

  def effect_label = effect || typeseq || "null variant"

  def gene_label
    string("gene_symbol") || string("dbnsfp_gene_symbol") || string("clinvar_gene_symbol") || "this gene"
  end

  def null_variant?
    NULL_EFFECTS.include?(effect) || canonical_splice_site?
  end

  # Intronic and within two bases of the junction. ANNOVAR writes the offset only on
  # the intronic side (`c.2511+1`), and `exonic;splicing` is the exon's own edge
  # bases, which are coding and are judged by their effect instead.
  def canonical_splice_site?
    regions = typeseq.to_s.split(";")
    return false unless regions.include?("splicing") && !regions.include?("exonic")

    distance = number("distance_splice_junction")
    !distance.nil? && distance <= CANONICAL_SPLICE_DISTANCE
  end

  # "Looked up" rather than "present": the writer only stores keys a source
  # returned, so a run where gnomAD never executed has no gnomad_* keys at all.
  # `available_fields` on the run is the authoritative record of what was queried;
  # the caller passes it in by including the keys with explicit nils where a lookup
  # found nothing.
  def frequency_evaluated?
    payload.key?("gnomad_exome_all") || payload.key?("gnomad_genome_all") ||
      payload.key?("gnomad_frequency_evaluated") ||
      payload.key?("gnomad_mito_af_carrier") ||
      (intragenic_copy_number? && payload.key?("cnv_population_matches"))
  end

  # chrM, flagged by the mitochondrial source. The marker is set for every chrM
  # locus whether or not gnomAD had anything to say, because it is a statement
  # about the contig rather than about the lookup.
  def mitochondrial? = payload["mitochondrial"].present?

  AF_KEYS = {
    "exome" => %w[gnomad_exome_all gnomad_exome_af_grpmax],
    "genome" => %w[gnomad_genome_all gnomad_genome_af_grpmax],
    # chrM has its own denominators over its own ploidy (E9). The nuclear
    # catalogs do not cover it at all, so before this every mitochondrial variant
    # reached the rarity predicates with no frequency and passed them.
    "mitochondrial" => %w[gnomad_mito_af_carrier],
    # gnomAD-SV's AC/AN, on a structural call matched by 50% reciprocal overlap.
    # Only an intragenic copy-number call reaches the criteria with it; every
    # other copy-number call is refused first. DGV and DECIPHER are not here:
    # they state carrier frequencies, which are not comparable with BA1's 5%.
    "sv" => %w[cnv_gnomad_sv_frequency]
  }.freeze

  def frequency_label = max_af_dataset == "sv" ? "gnomAD-SV" : "gnomAD"

  # The largest gnomAD frequency worth believing, and which dataset reported it.
  #
  # The dataset has to travel with the number because the FILTER column is
  # per-dataset. gnomAD exomes and genomes are different capture technologies
  # failing in different places: chr22:46620567 T>TAGGGGGC is AC0 in exomes and
  # 0.64 with 14,219 homozygotes in genomes. Pooling the filters lets the exome's
  # failure discredit a genome number it says nothing about.
  #
  # A plain maximum has the same problem in the other direction. If the flagged
  # dataset holds the *higher* number — an InbreedingCoeff 0.8 next to a PASS
  # 0.001 — taking the max hands every downstream criterion the artifact and
  # discards the measurement. So a dataset whose filter can inflate frequency is
  # set aside while any trustworthy one remains, and only used when it is all
  # there is. Which keeps BA1 honest and lets PM2 fire on the real 0.001.
  def max_af_reading
    return @max_af_reading if defined?(@max_af_reading)

    readings = AF_KEYS.flat_map do |dataset, keys|
      keys.filter_map { |key| number(key)&.then { |value| [ value, dataset ] } }
    end
    trusted = readings.reject { |(_, dataset)| gnomad_inflating_filters(dataset).any? }
    @max_af_reading = (trusted.presence || readings).max_by(&:first)
  end

  def max_af
    max_af_reading&.first
  end

  def max_af_dataset
    max_af_reading&.last
  end

  # Same three-state rule as the frequency fields: the context source only writes
  # a key where an interval overlapped, so absence of a repeat flag means "not in
  # a repeat" only when the source actually ran.
  def context_evaluated?
    payload.key?("low_complexity_region") || payload.key?("in_repeat_masker") ||
      payload.key?("in_simple_repeat") || payload.key?("in_segmental_duplication") ||
      payload.key?("context_evaluated")
  end

  def in_repeat?
    payload["low_complexity_region"] == true || payload["in_simple_repeat"] == true
  end

  # Everything that makes a genotype call at this locus untrustworthy. A segmental
  # duplication is the strongest of the three and the one `in_repeat?` does not
  # cover: BP3 and PM4 care whether an indel sits in a repeat unit, which is a
  # statement about the protein, while this is a statement about the alignment.
  # Spelled out because the two reasons a site is thinly covered are different
  # facts and a reviewer acts on them differently: a position outside the exome
  # capture region was never targeted, and one inside it that still reached few
  # samples is a sequencing problem.
  def poor_coverage_reason
    fraction = number("gnomad_callable_fraction")
    share = fraction ? "#{(fraction * 100).round(1)}% of" : "very few of"
    if payload["gnomad_outside_capture_region"] == true
      "outside gnomAD's exome capture regions, and genotyped in #{share} the callset — " \
        "absence here records what was not targeted rather than what is rare"
    else
      "genotyped in only #{share} gnomAD's samples, so #{PM2_UNMAPPABLE}"
    end
  end

  def low_mappability?
    payload["in_segmental_duplication"] == true || in_repeat?
  end

  def mappability_label
    return "a segmental duplication" if payload["in_segmental_duplication"] == true

    repeat_label
  end

  def repeat_label
    name = string("repeat_name")
    klass = string("repeat_class")
    return "a #{klass} repeat#{" (#{name})" if name}" if klass

    period = number("simple_repeat_period")
    period ? "a period-#{period.to_i} tandem repeat" : "a low-complexity region"
  end

  # gnomAD's own verdict on the site, not on the allele: PASS, or a `;`-joined
  # list of the filters it failed. Absent when the source did not match, which is
  # not a failure — it means there is no gnomAD site here to distrust.
  #
  # Pass a dataset ("exome"/"genome") to read one side; omit it to pool both,
  # which is what the PM2 caveat wants since it is reporting rather than judging.
  def gnomad_filters(dataset = nil)
    keys = dataset ? [ "gnomad_#{dataset}_filter" ] : %w[gnomad_exome_filter gnomad_genome_filter]
    keys.filter_map { |key| string(key) }
        .flat_map { |value| value.split(";") }
        .map(&:strip).reject { |f| f.empty? || f == "PASS" }
        .uniq
  end

  # The predicate on its own, with no side effect, so max_af_reading can weigh a
  # dataset without recording a refusal for a criterion that has not run yet.
  def gnomad_inflating_filters(dataset)
    gnomad_filters(dataset) & FREQUENCY_INFLATING_FILTERS
  end

  def gnomad_frequency_trustworthy?(code, dataset)
    suspect = gnomad_inflating_filters(dataset)
    return true if suspect.empty?

    @not_evaluated[code] = "gnomAD flags this site #{suspect.join(', ')} in #{dataset}s — an " \
                           "excess of heterozygotes, which is what collapsed paralogous " \
                           "regions look like — so its frequency may be an alignment " \
                           "artifact rather than a population estimate"
    false
  end

  def gnomad_filter_caveat
    failed = gnomad_filters
    return nil if failed.empty?

    " — but gnomAD flags this site #{failed.join(', ')}" \
      "#{', so the allele was never confidently genotyped rather than shown to be absent' if failed.include?('AC0')}"
  end

  def clingen_haploinsufficiency
    classifications = Array(payload.dig("gene_evidence", "clingen_dosage", "classifications"))
    return nil if classifications.empty?
    return :sufficient if classifications.any? { |c| c.to_s.match?(/sufficient evidence for haploinsufficiency/i) }
    return :none if classifications.any? { |c| c.to_s.match?(/no evidence for haploinsufficiency/i) }

    :other
  end

  # --- ClinGen expert-panel specifications ----------------------------------

  def panel_cut_offs?(code) = @rules.present? && @rules.cut_offs(code).any?

  # The frequency a panel's cut-off is stated on: gnomAD's filtering allele
  # frequency (the lower bound of a 95% interval, highest group) where the panel
  # says so, otherwise the allele frequency EUGLID's default rules read.
  # [value, dataset, label], or nil when gnomAD gives no such number.
  def panel_frequency(basis)
    if basis == "faf"
      readings = %w[exome genome].filter_map do |dataset|
        number("gnomad_#{dataset}_faf95_max")&.then { |value| [ value, dataset ] }
      end
      trusted = readings.reject { |(_, dataset)| gnomad_inflating_filters(dataset).any? }
      chosen = (trusted.presence || readings).max_by(&:first)
      chosen && [ chosen[0], chosen[1], "gnomAD filtering allele frequency" ]
    elsif max_af_reading
      [ max_af, max_af_dataset, "#{frequency_label} allele frequency" ]
    end
  end

  def compare(value, operator, threshold)
    case operator
    when ">=" then value >= threshold
    when ">" then value > threshold
    when "<=" then value <= threshold
    else value < threshold
    end
  end

  # ClinGen's SVI exempts well-established pathogenic alleles from BA1 (Ghosh et
  # al. 2018), and panels exempt founder and other common pathogenic alleles in
  # their own prose ("variant is excluded as founder pathogenic variant"). EUGLID
  # cannot read those lists, and a panel's lower cut-off is exactly where they
  # matter: on the eRepo benchmark it put the GAA intron 1 allele, HBB and
  # SERPINC1 alleles and CAPN3 and SGCA founder variants on the benign side,
  # where the results hide them by default. ClinVar at two stars or more is the
  # stand-in for "established": a common pathogenic allele is in it.
  PANEL_EXEMPTION_STARS = 2

  def clinvar_established_pathogenic
    significance = clinvar_significance
    return nil unless significance && clinvar_side(significance) == :pathogenic

    stars = number("clinvar_review_stars")
    stars && stars >= PANEL_EXEMPTION_STARS ? "#{significance} at #{stars.to_i} review stars" : nil
  end

  def panel_note(reading)
    conditions = reading["conditions"] ? "; the panel's further conditions are not checked" : ""
    "the #{@rules.name}#{conditions}"
  end

  # BA1 or BS1 under the panel's cut-offs, strongest first. BS1 is a band below
  # BA1, so it gives way when BA1 has fired.
  def panel_frequency_criterion(code)
    return nil unless frequency_evaluated?
    return nil if code == "BS1" && @fired.include?("BA1")

    @rules.cut_offs(code).each do |reading|
      value, dataset, label = panel_frequency(reading["basis"])
      if value.nil?
        if reading["basis"] == "faf" && max_af
          @not_evaluated[code] = "the #{@rules.name} states its cut-off on gnomAD's filtering allele " \
                                 "frequency, which gnomAD gives no value for here"
        end
        next
      end
      next unless compare(value, reading["operator"], reading["threshold"])
      next if reading["upper"] && value >= reading["upper"]
      return nil unless gnomad_frequency_trustworthy?(code, dataset)

      if (established = clinvar_established_pathogenic)
        @not_evaluated[code] = "#{label} #{format('%.3g', value)} meets the #{@rules.name}'s cut-off " \
                               "(#{reading['operator']} #{reading['threshold']}), but ClinVar holds this allele " \
                               "#{established}; panels exempt established pathogenic alleles, such as founder " \
                               "variants, in prose EUGLID does not read"
        return nil
      end

      strength = ClingenSpecification::Rules::SYMBOL.fetch(reading["strength"])
      @panel_cut_offs[code] = reading.slice("threshold", "operator", "upper", "basis", "strength")
      return criterion(code, strength,
                       "#{label} #{format('%.3g', value)} #{reading['operator']} #{reading['threshold']}, " \
                       "#{panel_note(reading)}")
    end
    nil
  end

  # PM2 under the panel's cut-off: {strength:, why:} when rare enough, false when
  # not. Absent from gnomAD, or no filtering frequency where the panel reads one,
  # is rare.
  def panel_rare(readings)
    readings.each do |reading|
      value, = panel_frequency(reading["basis"])
      next if value && !compare(value, reading["operator"], reading["threshold"])

      @panel_cut_offs["PM2"] = reading.slice("threshold", "operator", "basis", "strength")
      label = reading["basis"] == "faf" ? "gnomAD filtering allele frequency" : "#{frequency_label} allele frequency"
      shown = value ? "#{label} #{format('%.3g', value)} #{reading['operator']} #{reading['threshold']}" : "absent from gnomAD"
      return { strength: ClingenSpecification::Rules::SYMBOL.fetch(reading["strength"]),
               why: "#{shown}, #{panel_note(reading)}" }
    end
    false
  end

  # The panel's allowed strengths, over every criterion found: one it does not
  # use is withdrawn (with the reason, under not_evaluated), one found at a
  # strength it does not allow is lowered to the strongest it allows below that.
  # A frequency criterion already read under the panel's own cut-off is the
  # panel's already.
  def panel_strengths(criteria)
    return criteria unless @rules

    criteria.filter_map do |found|
      next found if @panel_cut_offs.key?(found.code)

      action, *detail = @rules.adjust(found.code, found.strength)
      case action
      when :keep then found
      when :withdraw
        @not_evaluated[found.code] = "#{detail.first} (EUGLID found it: #{found.why})"
        @panel_changes << { "code" => found.code, "action" => "withdrawn", "from" => found.strength.to_s, "why" => detail.first }
        nil
      when :lower, :raise
        strength, why = detail
        @panel_changes << { "code" => found.code, "action" => action == :raise ? "raised" : "lowered",
                            "from" => found.strength.to_s, "to" => strength.to_s, "why" => why }
        Criterion.new(code: found.code, strength: strength,
                      why: "#{found.why} — #{strength.to_s.tr('_', ' ')}: #{why}")
      end
    end
  end

  def specification_record
    return nil unless @rules

    unread = ClingenSpecification::FREQUENCY_CODES.filter_map do |code|
      next if @panel_cut_offs.key?(code)

      reason = @rules.unread(code)
      [ code, reason ] if reason
    end.to_h
    @rules.summary.merge(
      "cut_offs" => @panel_cut_offs.presence,
      "changes" => @panel_changes.presence,
      "unread" => unread.presence
    ).compact
  end

  def criterion(code, strength, why)
    @fired << code
    Criterion.new(code: code, strength: strength, why: why)
  end

  # --- ClinVar residue helpers, shared by PS1, PM5 and PM1 -------------------

  # An entry is credible evidence only if it is pathogenic-side *and* carries
  # enough review. A single submitter with no assertion criteria is not "a known
  # pathogenic variant", and PS1 at strong strength on one is how a VUS becomes a
  # reportable finding on somebody's unreviewed opinion.
  def credible(entries)
    Array(entries).select do |entry|
      %w[pathogenic likely_pathogenic].include?(entry["classification"]) &&
        entry["stars"].to_i >= @t[:ps1_min_stars]
    end
  end

  def star_bar = "#{@t[:ps1_min_stars]} review star(s) or better"

  def change_label
    ref = payload["protein_ref"]
    alt = payload["protein_alt"]
    return "this amino acid change" if ref.blank? || alt.blank?

    "p.#{ref}#{payload['protein_position']}#{alt} in #{gene_label}"
  end

  # One sentence for the two ways the lookup can be missing, told apart. A stage
  # that never ran and a variant with no residue are different facts, and reading
  # either as "nothing is known at this residue" is the mistake the whole payload
  # contract exists to prevent.
  # Both criteria are defined over a missense change *of the variant being
  # assessed*, and neither used to check that.
  #
  # Richards Table 3: PS1 is "same amino acid change as a previously established
  # pathogenic variant", PM5 is "novel **missense** change at an amino acid
  # residue where a different **missense** change ... has been seen before".
  # Everything the residue lookup returns is about ClinVar's side of that
  # comparison; whether our own variant is a missense substitution is a separate
  # fact, and it lives in `protein_ref`/`protein_alt`.
  #
  # PS1 was safe by construction — the index holds missense rows, where ref and
  # alt differ, so a synonymous change could never land in `same_change`. PM5 was
  # not. `other_changes` is everything at the residue that is *not* our change, so
  # a synonymous variant at a residue carrying a pathogenic missense collected the
  # whole set and PM5 fired: moderate evidence of pathogenicity for a variant that
  # does not alter the protein. A frameshift, which reaches here with a residue but
  # no substitution, did the same.
  #
  # Reachable on this data: six of fifteen residue-resolved candidates on one
  # chromosome of one healthy trio are synonymous. None had a ClinVar entry at the
  # residue, so nothing fired — the path was live and untravelled.
  #
  # A stop is not a substitution either. ANNOVAR spells a nonsense change `p.R123X`
  # and AminoAcid reads X as Ter, so `p.Arg123Ter` passed the old ref != alt test
  # and PM5 could fire on a stop-gain from a pathogenic missense at the residue.
  STOP_RESIDUES = %w[Ter *].freeze

  def missense_change?
    ref = payload["protein_ref"]
    alt = payload["protein_alt"]
    ref.present? && alt.present? && ref != alt &&
      !STOP_RESIDUES.include?(ref) && !STOP_RESIDUES.include?(alt)
  end

  # PM1's form of the same question. The residue is enough for PM1, which never
  # compares substitutions, so where the annotator found a position but ANNOVAR
  # spelled no substituted residue, its own effect answers instead.
  def residue_substituted?
    return missense_change? if payload["protein_ref"].present? && payload["protein_alt"].present?

    MISSENSE_EFFECTS.include?(effect)
  end

  def not_a_missense_change(code)
    ref = payload["protein_ref"]
    alt = payload["protein_alt"]
    what = if ref.blank? || alt.blank?
      "this variant does not make an amino acid substitution"
    elsif STOP_RESIDUES.include?(alt)
      "p.#{ref}#{payload['protein_position']}#{alt} is a premature stop"
    elsif STOP_RESIDUES.include?(ref)
      "p.#{ref}#{payload['protein_position']}#{alt} is a stop loss"
    else
      "p.#{ref}#{payload['protein_position']}#{alt} leaves the residue unchanged"
    end
    "#{code} is defined over a missense change and #{what}"
  end

  def clinvar_residue_gap
    if payload["protein_position"].blank?
      "no protein residue could be resolved for this variant"
    else
      "ClinVar's residue index was not consulted for this run"
    end
  end

  def transcript_caveat(residue)
    return "" unless residue["transcript_agrees"] == false

    " — though ClinVar numbered that residue on a different transcript, so check " \
      "the two agree before relying on it"
  end

  def number(key)
    value = payload[key]
    return nil if value.nil? || value == "" || value == "."

    Float(value, exception: false)
  end

  def string(key)
    value = payload[key]
    return nil if value.nil?

    text = value.is_a?(Array) ? value.first.to_s : value.to_s
    text = text.strip
    text.empty? || %w[. NA NaN].include?(text) ? nil : text
  end
end
