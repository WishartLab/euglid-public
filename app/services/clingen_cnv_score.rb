# Suggests a ClinGen CNV score for one copy-number call from the annotations
# already on it. Pure: a payload hash in, a score out, no database and no I/O.
#
# The published standard is Riggs et al., *Genet Med* 2020 — a points system with
# five sections, separate rubrics for loss and gain, and a total that maps to the
# five-tier classification. Most of a lab's time on a CNV goes into filling in that
# worksheet from exactly the fields the structural source has already looked up.
#
# **What this is NOT.** It does not classify CNVs. `classification` is the
# arithmetic of the standard applied to the sections below, and it is a starting
# point for a human. The analyst's own call lives in `variant_assessments`, is
# entered by a person, and is the only classification this system treats as
# authoritative. This mirrors AcmgEvidence exactly, and for the same reason.
#
# **What is deliberately not scored.** Section 4 is case–control and case-level
# evidence, and its weight turns on whether a reported patient's phenotype matches
# this one. That is a judgement about two clinical pictures, not an overlap
# calculation, and nothing in this pipeline has the patient's phenotype. Section 4
# is therefore surfaced as evidence with a score of zero, every time, and said so.
# Section 2's partial-overlap branches (2B–2E for a loss) are the same story: which
# end of the gene, which exons, and whether the last exon carries other pathogenic
# variants are all judgements this pipeline cannot make. They are reported by name
# with the points they *could* carry, and contribute nothing until a human decides.
#
# Where the automation stops is stated per section rather than left to inference,
# which is the same honesty rule the rest of the pipeline follows: an absent
# section must be distinguishable from a section evaluated at zero.
class ClingenCnvScore
  LOSS = "loss".freeze
  GAIN = "gain".freeze
  BOTH = "both".freeze

  # `weight` is the section-4 de novo category a section-5 code was weighed on
  # (4A-4D), so a reader sees why a 5A carries 0.15 and not 0.45 without parsing
  # the sentence. nil on every other section.
  Section = Data.define(:code, :points, :why, :weight) do
    def initialize(code:, points:, why:, weight: nil) = super
  end

  Score = Data.define(:kind, :sections, :total, :classification, :not_evaluated, :evidence) do
    def codes = sections.map(&:code)

    def to_payload
      {
        "cnv_score" => total,
        "cnv_classification" => classification.to_s,
        "cnv_score_sections" => sections.to_h do |section|
          [ section.code, { "points" => section.points, "why" => section.why, "weight" => section.weight }.compact ]
        end,
        "cnv_score_not_evaluated" => not_evaluated,
        "cnv_case_evidence" => evidence
      }.compact_blank
    end
  end

  # Riggs et al. 2020, Table 1. The bands are symmetric and the gap between
  # 0.90 and 0.99 is what separates likely pathogenic from pathogenic.
  def self.classify(total)
    return :pathogenic        if total >= 0.99
    return :likely_pathogenic if total >= 0.90
    return :likely_benign     if total <= -0.90 && total > -0.99
    return :benign            if total <= -0.99

    :uncertain_significance
  end

  # Section 3 counts protein-coding RefSeq genes wholly or partially included, and
  # the bands differ by direction: a duplication has to be substantially bigger
  # than a deletion before gene count alone says anything. Getting these the same
  # way round for both would over-score every large duplication.
  GENE_BANDS = {
    LOSS => [ [ 35, 0.90, "3C" ], [ 25, 0.45, "3B" ] ],
    GAIN => [ [ 50, 0.90, "3C" ], [ 35, 0.45, "3B" ] ]
  }.freeze

  # ClinGen's dosage vocabulary. Only "sufficient evidence" carries section 2A;
  # everything below it is explicitly not enough for the full point, which is the
  # discipline that keeps 2A from firing on a gene somebody once suspected.
  SUFFICIENT = {
    LOSS => "Sufficient Evidence for Haploinsufficiency",
    GAIN => "Sufficient Evidence for Triplosensitivity"
  }.freeze
  RATING_KEY = { LOSS => "haploinsufficiency", GAIN => "triplosensitivity" }.freeze

  # Above this, and with a curated benign-region match, a CNV is an established
  # polymorphism rather than merely something DGV has seen once. Presence in DGV
  # alone is deliberately not enough — the standard is explicit that a database
  # hit is not an established benign region, and treating it as one would score
  # -1.00 on every CNV in a common repeat.
  ESTABLISHED_BENIGN_FREQUENCY = 0.01

  # The ceiling that separates a specific phenotype (4B) from a merely consistent
  # one (4C) when section 5 weighs a call, and it is the same number AcmgEvidence
  # uses for PP4 — both are asking "could many things cause this presentation?"
  # about the same matched terms, and answering it two ways would be indefensible.
  SPECIFIC_GENES_PER_TERM = AcmgEvidence::DEFAULTS.fetch(:pp4_max_genes_per_term)

  # Section 5 weighs a de novo call on section 4's de novo scale (Riggs et al.
  # 2020, Table 1: "5A: use the appropriate category from de novo scoring section
  # in section 4"), by how specific the patient's phenotype is for the genes in
  # the call. Confirmed de novo (both parents tested) and assumed de novo carry
  # different points at each level.
  PHENOTYPE_LEVELS = {
    "4A" => "the patient's phenotype is highly specific and relatively unique to the gene(s) here",
    "4B" => "the patient's phenotype is highly specific for the gene(s) here, though not unique to them",
    "4C" => "the patient's phenotype is consistent with the gene(s) here, but not highly specific",
    "4D" => "the patient's phenotype is not what the gene(s) here are expected to cause"
  }.freeze
  DE_NOVO_POINTS = {
    confirmed: { "4A" => 0.45, "4B" => 0.30, "4C" => 0.15, "4D" => 0.0 },
    assumed: { "4A" => 0.30, "4B" => 0.15, "4C" => 0.10, "4D" => 0.0 }
  }.freeze

  # Section 5's other rows, for a call the proband inherited. 5B and 5C lower the
  # score when the transmitting parent is apparently unaffected, by how specific
  # the patient's own phenotype is; 5D is segregation with an affected relative,
  # which scores only from three informative meioses (4F), so one affected parent
  # in a trio is 5D at zero; 5F is inheritance unavailable or uninformative.
  INHERITED_FROM_UNAFFECTED = { specific: [ "5B", -0.30 ], other: [ "5C", -0.15 ] }.freeze

  # Sections whose weight is a clinical judgement rather than an overlap. Listed
  # so a reader can see the boundary of the automation instead of inferring it
  # from silence, and so the points they could carry are visible to whoever is
  # about to make that judgement.
  HUMAN_SECTIONS = {
    LOSS => {
      "2C-2E" => "partial overlap of an established haploinsufficient gene — which end, " \
                 "which exons, and whether the last exon carries other pathogenic variants " \
                 "(0 to 0.90)",
      "4" => "case–control and case-level evidence, weighted by whether a reported " \
             "patient's phenotype matches this one (-0.90 to 0.90)",
      "5" => "weighing the inheritance by the patient's phenotype: a de novo call (5A) on " \
             "section 4's 4A-4D scale, an inheritance from an unaffected parent as 5B or 5C " \
             "(-0.45 to 0.45) — needs the patient's phenotype"
    }.freeze,
    GAIN => {
      "2I" => "both breakpoints within one gene, which may act as a loss-of-function " \
              "sequence variant (0 to 0.90)",
      "4" => "case–control and case-level evidence, weighted by whether a reported " \
             "patient's phenotype matches this one (-0.90 to 0.90)",
      "5" => "weighing the inheritance by the patient's phenotype: a de novo call (5A) on " \
             "section 4's 4A-4D scale, an inheritance from an unaffected parent as 5B or 5C " \
             "(-0.45 to 0.45) — needs the patient's phenotype"
    }.freeze
  }.freeze

  # `parents` is the affected status of each parent sequenced in the run, by role
  # ({ "mother" => false, "father" => nil }): section 5 weighs an inherited call by
  # whether the parent who transmitted it is affected. A parent absent from the run
  # is absent from the hash.
  # `family_problem` is the family check's sentence when a declared parent is not
  # the proband's (FamilyCheck#parent_problem): section 5 then weighs nothing.
  def self.assess(payload, inheritance: nil, parents: {}, family_problem: nil)
    new(payload, inheritance: inheritance, parents: parents, family_problem: family_problem).assess
  end

  # Section 2E for a loss, 2I for a gain: both breakpoints inside one gene. The
  # standard does not score these as copy-number events; it calls them gene-level
  # sequence variants and sends them to the sequence-variant framework (PVS1, with
  # the ClinGen SVI specifications). So they are assessed by AcmgEvidence and not
  # here, and each call carries one classification rather than two that disagree.
  #
  # It matters because the structural source labels every deletion of 50 bp or
  # more a copy-number call, and a small-variant caller emits plenty of those. On
  # GIAB's two trios (29 October) every one of them was 50-999 bp, and 29 that
  # fell in coding exons, frameshifts and splice-site losses among them, were
  # never evaluated for PVS1 or PM4: ACMG declined them and this scored them all
  # uncertain.
  #
  # `relation` is the structural source's: "contained_by" means the call lies
  # within the gene. Every coding gene it touches must hold it, so a deletion that
  # also removes a whole nested gene, or runs off one end, stays a copy-number call
  # (2A-2D). cnv_genes is truncated past a few dozen entries, which no intragenic
  # call reaches, and the count check keeps a truncated list from passing.
  def self.intragenic?(payload)
    genes = Array(payload["cnv_genes"])
    genes.any? && genes.size == payload["cnv_gene_count"].to_i &&
      genes.all? { |gene| gene["relation"] == "contained_by" }
  end

  def initialize(payload, inheritance: nil, parents: {}, family_problem: nil)
    @payload = payload || {}
    @inheritance = inheritance.to_s.presence
    @parents = (parents || {}).to_h { |role, affected| [ role.to_s, affected ] }
    @family_problem = family_problem.presence
  end

  # nil rather than a zero score when this is not a copy-number call at all. An
  # SNV scored 0 and classified "uncertain" would be indistinguishable from a CNV
  # the standard genuinely places there. nil too for an intragenic call, which the
  # standard itself hands to the sequence-variant framework (see .intragenic?).
  def assess
    return nil unless direction
    return nil if self.class.intragenic?(payload)

    sections = [ section_1, section_2, section_3, section_5 ].compact
    total = sections.sum(&:points).round(2)

    Score.new(
      kind: direction, sections: sections, total: total,
      classification: self.class.classify(total),
      not_evaluated: reserved_sections,
      evidence: case_evidence
    )
  end

  private

  attr_reader :payload, :inheritance, :parents

  # Section 5 stops being "reserved for a human" once a phenotype has been
  # recorded and section_5 has weighed it. Leaving it listed would tell the reader
  # the score is missing points it has in fact already counted.
  def reserved_sections
    reserved = HUMAN_SECTIONS.fetch(direction).dup
    reserved.delete("5") if phenotype_fit.first
    reserved
  end

  # [level, sentence]: the section-4 de novo category (4A-4D) the patient's
  # phenotype falls in for the genes in this call, and the sentence that says
  # which terms decided. level is nil when no phenotype was weighed: the standard
  # has no category for that, so the score uses the 4C weight as a floor rather
  # than claiming the patient was checked.
  #
  # Exomiser's PP4 grade decides where Exomiser classified the call (strong or
  # stronger is 4A, moderate 4B, supporting 4C). That mapping is EUGLID's; the
  # grade is Exomiser's. Otherwise the in-house match decides: a narrowest matched
  # term annotated to at most SPECIFIC_GENES_PER_TERM genes is 4B — specific, but
  # a term shared by dozens of genes is not "unique", which 4A needs — a broader
  # one is 4C, and a recorded phenotype that overlaps nothing the genes are known
  # to cause is 4D.
  def phenotype_fit
    @phenotype_fit ||= weigh_phenotype
  end

  def weigh_phenotype
    if (exomiser = AcmgEvidence.exomiser_pp4(payload))
      strength, why = exomiser
      return [ nil, "Exomiser made no PP4 call (#{why})" ] unless strength

      level = { very_strong: "4A", strong: "4A", moderate: "4B", supporting: "4C" }.fetch(strength)
      return [ level, "#{PHENOTYPE_LEVELS.fetch(level)}: #{why}" ]
    end

    return [ nil, "no phenotype was recorded for this patient" ] unless payload.key?("phenotype_match")

    match = payload["phenotype_match"]
    if match.blank?
      return [ "4D", "#{PHENOTYPE_LEVELS.fetch('4D')}: the recorded phenotype overlaps nothing " \
                     "they are annotated to cause" ]
    end

    named = Array(match["names"]).first(3).join(", ").presence ||
            Array(match["terms"]).first(3).join(", ")
    spread = match["min_genes_per_term"]
    if spread && spread <= SPECIFIC_GENES_PER_TERM
      [ "4B", "#{PHENOTYPE_LEVELS.fetch('4B')}: #{named}, whose narrowest matched term is " \
              "annotated to #{spread} gene(s)" ]
    else
      [ "4C", "#{PHENOTYPE_LEVELS.fetch('4C')}: #{named}, on terms too general to call it specific" ]
    end
  end

  # An unspecified <CNV> — a caller declining to say which direction — is scored
  # as a loss. That is the conservative reading: loss reaches the gene-count bands
  # sooner and is the direction haploinsufficiency evidence applies to, so it is
  # the branch more likely to flag a CNV for review rather than dismiss it.
  def direction
    kind = payload["cnv_kind"].to_s
    return kind if [ LOSS, GAIN ].include?(kind)

    LOSS if kind == BOTH
  end

  # --- section 1: is there anything in it -----------------------------------

  def section_1
    coding = payload["cnv_gene_count"].to_i
    noncoding = payload["cnv_noncoding_gene_count"].to_i

    if coding.zero? && noncoding.zero?
      # Only RefSeq genes were checked. An enhancer or a regulatory element is a
      # known functionally important element too, and nothing here can see one, so
      # the reason says what was actually looked at rather than implying more.
      return Section.new(code: "1B", points: -0.60,
                         why: "no RefSeq gene, coding or non-coding, overlaps this interval " \
                              "(regulatory elements were not checked)")
    end

    described = [
      ("#{coding} protein-coding gene#{'s' unless coding == 1}" if coding.positive?),
      ("#{noncoding} non-coding" if noncoding.positive?)
    ].compact.join(", ")
    Section.new(code: "1A", points: 0.0, why: "overlaps #{described}")
  end

  # --- section 2: established dosage-sensitive and benign regions -----------

  def section_2
    complete = complete_dosage_overlap
    if complete
      return Section.new(code: "2A", points: 1.00,
                         why: "wholly contains #{complete}, which ClinGen rates as having " \
                              "#{SUFFICIENT.fetch(direction).downcase.sub('sufficient evidence for ', '')} " \
                              "sufficient to be established")
    end

    benign = established_benign
    return benign if benign

    partial = partial_dosage_overlap
    return nil if partial.nil?

    # Scored zero on purpose, and recorded rather than dropped: an established
    # dosage-sensitive gene is under this CNV, and the reason it earns no points
    # here is that deciding which branch of 2C-2E applies is a human's job.
    Section.new(code: "2B", points: 0.0,
                why: "partially overlaps #{partial} — see the 2C-2E branches, which need " \
                     "a human to say which end and which exons are involved")
  end

  def complete_dosage_overlap
    established = dosage_regions.select { |r| r["relation"] == "contains" }
    established.first&.fetch("name", nil)
  end

  def partial_dosage_overlap
    dosage_regions.reject { |r| r["relation"] == "contains" }.first&.fetch("name", nil)
  end

  # Only entries ClinGen rates as *established* in the direction that matters. A
  # duplication of a haploinsufficient gene is not a triplosensitivity finding,
  # and scoring it as one is the single easiest way to invert a CNV conclusion.
  def dosage_regions
    @dosage_regions ||= Array(payload["cnv_clingen_dosage_regions"]).select do |region|
      region.is_a?(Hash) && region[RATING_KEY.fetch(direction)] == SUFFICIENT.fetch(direction)
    end
  end

  # A curated benign-region match *and* a frequency that makes it a polymorphism.
  # Either alone is not an "established benign region": DGV holds one-off calls
  # from single studies, and a low-frequency gold-standard entry is a real region
  # that is nonetheless not common.
  def established_benign
    return nil unless payload["cnv_benign_gold_standard"]

    frequency = payload["cnv_population_frequency"]
    return nil unless frequency.is_a?(Numeric) && frequency >= ESTABLISHED_BENIGN_FREQUENCY

    code = direction == LOSS ? "2F" : "2C"
    Section.new(code: code, points: -1.00,
                why: "matches DGV's curated gold-standard region at #{percent(frequency)} " \
                     "in healthy cohorts — an established benign copy-number region")
  end

  # --- section 3: how much of the genome ------------------------------------

  def section_3
    genes = payload["cnv_gene_count"]
    return nil unless genes.is_a?(Numeric)

    band = GENE_BANDS.fetch(direction).find { |threshold, _, _| genes >= threshold }
    return Section.new(code: "3A", points: 0.0,
                       why: "#{genes} protein-coding gene#{'s' unless genes == 1}, " \
                            "below the #{GENE_BANDS.fetch(direction).last.first} this " \
                            "direction scores from") if band.nil?

    _, points, code = band
    Section.new(code: code, points: points,
                why: "#{genes} protein-coding genes wholly or partially included")
  end

  # --- section 5: inheritance -----------------------------------------------

  # Section 5, in the standard's own codes (Riggs et al. 2020, Table 1; Table 2
  # reads the same for a gain). Until 2 December 2026 this emitted 5A/5B/5C/5D as
  # if they were the de novo weights — 0.45/0.30/0.15 for a confirmed de novo by
  # phenotype, 0.10 for an assumed one. The points were the standard's but the
  # codes were not: there, 5B and 5C are *negative* (inherited from an apparently
  # unaffected parent) and 5D is segregation, so a reviewer reading "5C +0.15"
  # read a different section from the one scored.
  #
  #   5A  de novo, weighed on section 4's 4A-4D scale by the patient's phenotype
  #       (confirmed 0.45/0.30/0.15/0; assumed 0.30/0.15/0.10/0). With no
  #       phenotype weighed, the 4C weight is the floor: "nobody said" must never
  #       score higher than "checked and it fits".
  #   5B  inherited from an apparently unaffected parent, specific phenotype: -0.30
  #   5C  inherited from an apparently unaffected parent, otherwise: -0.15
  #   5D  segregates with an affected parent: one meiosis, below the three that
  #       segregation needs to score (4F), so 0
  #   5F  inheritance unavailable or uninformative: 0
  def section_5
    if @family_problem && inheritance && inheritance != RunVariant::UNKNOWN
      return uninformative("inheritance is not weighed: it rests on the declared parents, and the family " \
                           "check found that #{@family_problem}")
    end

    level, fit = phenotype_fit
    case inheritance
    when RunVariant::DE_NOVO
      de_novo_section(:confirmed, level, fit, "de novo, confirmed against both parents")
    when RunVariant::DE_NOVO_UNCONFIRMED
      de_novo_section(:assumed, level, fit, "absent from both parents' calls but not confirmed (a no-call in a " \
                                            "parent is not a reference call), so scored as assumed de novo")
    when RunVariant::MATERNAL then inherited_section(%w[mother], level, fit)
    when RunVariant::PATERNAL then inherited_section(%w[father], level, fit)
    when RunVariant::INHERITED, RunVariant::FROM_TESTED_PARENT
      inherited_section(parents.keys & %w[mother father], level, fit)
    when RunVariant::X_LINKED
      uninformative("hemizygous from a carrier mother — an unaffected carrier mother is what X-linked " \
                    "recessive inheritance predicts, so 5B/5C are not applied automatically")
    when RunVariant::HOM_RECESSIVE, RunVariant::COMP_HET
      uninformative("biallelic, from carrier parents — unaffected carrier parents are what recessive " \
                    "inheritance predicts, so 5B/5C are not applied automatically")
    when RunVariant::NOT_FROM_TESTED_PARENT
      uninformative("absent from the one parent sequenced; the other was not tested")
    else
      uninformative("inheritance is unavailable: no parents were sequenced with this patient")
    end
  end

  def de_novo_section(confidence, level, fit, how)
    weights = DE_NOVO_POINTS.fetch(confidence)
    if level
      Section.new(code: "5A", points: weights.fetch(level), weight: level,
                  why: "#{how}; weighed as #{level} because #{fit}")
    else
      Section.new(code: "5A", points: weights.fetch("4C"),
                  why: "#{how}; scored at the 4C weight, the floor, because #{fit} — a human with " \
                       "one can raise it to #{weights.fetch('4B')} or #{weights.fetch('4A')}")
    end
  end

  def inherited_section(roles, level, fit)
    carriers = roles.select { |role| parents.key?(role) }
    who = carriers.empty? ? "a parent" : carriers.join(" or ")
    statuses = carriers.map { |role| parents[role] }
    if statuses.empty? || statuses.any?(&:nil?)
      return uninformative("inherited from the #{who}, whose affected status was not given — " \
                           "the standard weighs inheritance by it (5B-5E)")
    end

    if statuses.all?(false)
      key = %w[4A 4B].include?(level) ? :specific : :other
      code, points = INHERITED_FROM_UNAFFECTED.fetch(key)
      phenotype = level ? fit : "the patient's phenotype is not recorded as specific (#{fit})"
      return Section.new(code: code, points: points, weight: level,
                         why: "inherited from the apparently unaffected #{who}, and #{phenotype}")
    end

    return Section.new(code: "5D", points: 0.0, why: "segregates with the affected #{who}: one informative " \
                                                       "meiosis, below the three segregation needs to score (4F)") if statuses.all?(true)

    uninformative("both parents carry it and only one is affected, so which one transmitted it is unknown")
  end

  def uninformative(why) = Section.new(code: "5F", points: 0.0, why: why)

  # --- section 4: evidence, never a score -----------------------------------

  # ClinVar's structural variants are the affected-individual side of the
  # catalogs, and a pathogenic match there is the strongest case evidence this
  # pipeline can assemble. It is still not section 4: that section is weighted by
  # phenotype match, and a laboratory's classification is not a patient's
  # phenotype. Assembled for the human who has to do section 4, and scored zero.
  def case_evidence
    evidence = {}
    matches = payload["cnv_clinvar_matches"].to_i
    if matches.positive?
      evidence.merge!(
        "clinvar_sv_matches" => matches,
        "clinvar_sv_significance" => payload["cnv_clinvar_significance"],
        "clinvar_sv_records" => Array(payload["cnv_clinvar_records"]).first(5),
        # Reciprocal overlap measured against approximate breakpoints is a confident
        # number resting on an inexact one. Whoever weighs this evidence should see
        # that before they weigh it.
        "boundaries_approximate" => payload["cnv_clinvar_imprecise"],
        "recurrent_regions" => payload["cnv_clingen_recurrent_regions"]
      )
    end
    evidence["section_4_candidates"] = section_4_candidates
    evidence.compact.presence
  end

  # Section 4 as the published trio studies fill it by hand from DECIPHER: an
  # affected individual's CNV of the same size or smaller, over the same genes,
  # with a similar phenotype supports pathogenicity; a larger one removes more and
  # does not help. The structural source finds ClinVar's pathogenic and likely
  # pathogenic CNVs that share a protein-coding gene with this call, on plain
  # overlap, and says how each sits against it. The phenotype comparison is the
  # curator's, so these are candidates for section 4 and earn nothing here.
  #
  # nil when the structural source did not look (an annotation from before it
  # did), which is not the same as looking and finding none. The records stay in
  # `cnv_clinvar_case_overlaps`, where the evidence panel reads them; this carries
  # the counts, the sentence and the first few, as the reciprocal block does.
  def section_4_candidates
    return nil unless payload.key?("cnv_clinvar_case_overlap_count")

    count = payload["cnv_clinvar_case_overlap_count"].to_i
    within = payload["cnv_clinvar_case_within_count"].to_i
    {
      "count" => count,
      "same_size_or_smaller" => within,
      "summary" => section_4_summary(count, within),
      "records" => Array(payload["cnv_clinvar_case_overlaps"]).first(5)
    }
  end

  def section_4_summary(count, within)
    if count.zero? && payload["cnv_gene_count"].to_i.zero?
      return "no protein-coding gene is under this call, so no ClinVar CNV can share one"
    end
    if count.zero?
      return "no pathogenic or likely pathogenic ClinVar CNV of the same direction in an " \
             "affected individual overlaps these genes"
    end

    found =
      if count == 1
        "1 pathogenic or likely pathogenic ClinVar CNV in an affected individual overlaps " \
          "these genes, and it is #{'not ' if within.zero?}the same size or smaller"
      else
        "#{count} pathogenic or likely pathogenic ClinVar CNVs in affected individuals " \
          "overlap these genes, #{within} of them the same size or smaller"
      end
    "#{found}. One the same size or smaller supports pathogenicity if the phenotype matches; " \
      "a larger one is not informative. Not scored: the phenotype comparison is a curator's"
  end

  def percent(value) = "#{(value * 100).round(2)}%"
end
