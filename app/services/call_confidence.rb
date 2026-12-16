# Whether a small variant's call is to be believed, from what the VCF holds
# (docs/VARIANT_PIPELINE.md, "Call confidence"). Two groups of checks, every
# threshold a published one:
#
# - **The person's reads**, with slivar's rare-disease thresholds (the config of
#   bioservice/tools/slivar/slivar-functions.js, v0.3.1, which the de novo gate
#   runs): genotype quality at least 20 (10 for a son's X), at least 6 reads, a
#   heterozygote's allele balance 0.2-0.8, a homozygote's above 0.98. For a de
#   novo call, the parents too: each below 0.02 and fewer than 2 alt reads
#   between them.
# - **The site**, with GATK's hard-filter limits for the metrics the caller wrote
#   (QD, FS, SOR, MQ, MQRankSum, ReadPosRankSum; SNV and indel limits differ),
#   VQSR's own reading where it ran (VQSLOD below 0, NEGATIVE_TRAIN_SITE), a
#   FILTER other than PASS, and GIAB's difficult regions (stratifications v3.6).
#   A metric the caller did not write is not checked: DRAGEN writes no QD, FS or
#   SOR, DeepVariant none of them.
#
# The verdict, as the user set it on 2026-12-07: **likely artifact** when both
# groups flag the call, or when the de novo call recurs in the owner's other runs
# (counted only when asked for); **check reads** when one group does; **solid**
# when neither does. The verdict never changes a class: it sinks the call in the
# candidate list and keeps it out of the leading candidates.
class CallConfidence
  SOLID = "solid".freeze
  CHECK_READS = "check_reads".freeze
  LIKELY_ARTIFACT = "likely_artifact".freeze
  VERDICTS = [ SOLID, CHECK_READS, LIKELY_ARTIFACT ].freeze

  READS = "reads".freeze
  SITE = "site".freeze
  RECURRENCE = "recurrence".freeze

  # slivar v0.3.1's config and hq1().
  MIN_GQ = 20
  MIN_MALE_X_GQ = 10
  MIN_READS = 6
  MIN_HET_AB = 0.2
  MAX_HOM_REF_AB = 0.02
  MIN_HOM_ALT_AB = 0.98
  MAX_PARENT_ALT_READS = 1
  # x_denovo(): a son's X allele balance.
  MIN_MALE_X_AB = 0.3

  # GATK, "Hard-filtering germline short variants": [metric, comparison, limit, words].
  SNV_LIMITS = [
    [ :qd, :<, 2.0, "QD (quality by depth)" ], [ :fs, :>, 60.0, "FS (strand bias)" ],
    [ :sor, :>, 3.0, "SOR (strand odds ratio)" ], [ :mq, :<, 40.0, "MQ (mapping quality)" ],
    [ :mq_rank_sum, :<, -12.5, "MQRankSum (alt reads' mapping quality against ref's)" ],
    [ :read_pos_rank_sum, :<, -8.0, "ReadPosRankSum (alt allele near read ends)" ]
  ].freeze
  INDEL_LIMITS = [
    [ :qd, :<, 2.0, "QD (quality by depth)" ], [ :fs, :>, 200.0, "FS (strand bias)" ],
    [ :sor, :>, 10.0, "SOR (strand odds ratio)" ],
    [ :read_pos_rank_sum, :<, -20.0, "ReadPosRankSum (alt allele near read ends)" ]
  ].freeze
  SNV_CLASSES = [ Allele::SNV, Allele::MNV ].freeze
  SMALL_CLASSES = [ Allele::SNV, Allele::MNV, Allele::INS, Allele::DEL, Allele::INDEL ].freeze
  MAX_ALLELE_LENGTH = 50
  DE_NOVO = [ RunVariant::DE_NOVO, RunVariant::DE_NOVO_LOW_SUPPORT ].freeze
  X_LABELS = %w[chrX X].freeze

  Person = Data.define(:role, :name, :sex, :zygosity, :gq, :ref, :alt, :depth) do
    def reference_block? = zygosity == VariantCall::HOM_REF && ref.nil? && alt.nil? && depth.present?

    # A reference block holds depth, not allele depths: GATK GenotypeGVCFs reads
    # it as all reference (tools/denovo_gate.py), and so does this.
    def reads = reference_block? ? depth : ([ ref, alt ].compact.sum if ref || alt)
    def alt_reads = reference_block? ? 0 : alt
    def balance = reads.to_i.positive? && alt_reads ? alt_reads.to_f / reads : nil
  end

  # `site` holds the run_variants metrics (qd, fs, mq, mq_rank_sum,
  # read_pos_rank_sum, vqslod, filter_status) and INFO's SOR and
  # NEGATIVE_TRAIN_SITE; `context` the annotation's in_giab_difficult.
  # `recurrence` is how many of the owner's other runs call it de novo, or nil
  # when that was not counted. Returns nil for what has no reads to read: a
  # copy-number or structural call, a long allele, chrM.
  def self.judge(variant_class:, ref:, alt:, chrom:, inheritance:, people:, site:, context:, recurrence: nil)
    return nil unless small?(variant_class, ref, alt) && !%w[chrM MT M].include?(chrom.to_s)

    new(variant_class:, chrom:, inheritance:, people:, site:, context:, recurrence:).to_h
  end

  # A short sequence-resolved allele. A structural caller's DEL or INS is
  # symbolic (`<DEL>`, `<INS>`) or a breakend, with a class as short as a small
  # variant's and no allele depths, so it is not one.
  def self.small?(variant_class, ref, alt)
    alt = alt.to_s
    SMALL_CLASSES.include?(variant_class) && ref.to_s.length <= MAX_ALLELE_LENGTH && alt.length <= MAX_ALLELE_LENGTH &&
      !alt.start_with?("<") && !alt.match?(/[\[\]]/)
  end

  def initialize(variant_class:, chrom:, inheritance:, people:, site:, context:, recurrence:)
    @snv = SNV_CLASSES.include?(variant_class)
    @x = X_LABELS.include?(chrom.to_s)
    @inheritance = inheritance
    @people = people
    @site = site.to_h.symbolize_keys
    @context = context.to_h
    @recurrence = recurrence
    @flags = []
  end

  def to_h
    proband = @people.find { |person| person.role == Sample::PROBAND }
    read_proband(proband) if proband
    read_parents if DE_NOVO.include?(@inheritance)
    read_site
    recurrent = DE_NOVO.include?(@inheritance) && @recurrence.to_i.positive?
    if recurrent
      flag(RECURRENCE, "recurrent", "Also called de novo in #{count(@recurrence, 'other run')} of this owner's; " \
                                    "a true de novo rarely recurs at the same base in unrelated children.")
    end

    groups = @flags.map { |item| item["group"] }.uniq - [ RECURRENCE ]
    verdict = if recurrent || groups.size == 2 then LIKELY_ARTIFACT
    elsif groups.any? then CHECK_READS
    else SOLID
    end
    { "verdict" => verdict, "flags" => @flags, "people" => @people.map { |person| person_json(person) },
      "site" => site_json, "recurrence" => @recurrence }
  end

  private

  def read_proband(person)
    common(person, "the proband")
    balance = person.balance
    return unless balance

    if son_x?(person) && DE_NOVO.include?(@inheritance) && balance <= MIN_MALE_X_AB
      flag(READS, "proband_low_balance", "Only #{percent(balance)} of the proband's reads carry it; " \
                                         "a son's new X allele is expected above 30%.")
    elsif person.zygosity == VariantCall::HET && balance < MIN_HET_AB
      flag(READS, "proband_low_balance", "Only #{percent(balance)} of the proband's reads carry it; " \
                                         "a heterozygote is expected at 20-80%.")
    elsif person.zygosity == VariantCall::HET && balance > 1 - MIN_HET_AB
      flag(READS, "proband_high_balance", "#{percent(balance)} of the proband's reads carry it, " \
                                          "high for a heterozygote (20-80%).")
    elsif [ VariantCall::HOM_ALT, VariantCall::HEMI ].include?(person.zygosity) && balance <= MIN_HOM_ALT_AB
      flag(READS, "proband_hom_balance", "#{percent(balance)} of the proband's reads carry it, " \
                                         "low for a homozygote (above 98%).")
    end
  end

  def read_parents
    parents = @people.select { |person| [ Sample::MOTHER, Sample::FATHER ].include?(person.role) }
    parents.each do |person|
      who = "the #{person.role}"
      common(person, who)
      balance = person.balance
      next unless balance && balance >= MAX_HOM_REF_AB

      flag(READS, "#{person.role}_alt_reads", "#{percent(balance)} of #{who}'s reads carry it " \
                                             "(#{person.alt_reads} of #{person.reads}); a parent without it should be under 2%.")
    end
    alt = parents.sum { |person| person.alt_reads.to_i }
    return unless alt > MAX_PARENT_ALT_READS

    flag(READS, "parents_alt_reads", "The parents have #{count(alt, 'alt read')} between them; " \
                                     "slivar's de novo test allows at most 1.")
  end

  # hq1(): genotype quality 10 rather than 20 for a male's X.
  def common(person, who)
    if person.reads.nil?
      flag(READS, "#{person.role}_no_reads", "No read counts for #{who} at this position.")
    elsif person.reads < MIN_READS
      flag(READS, "#{person.role}_few_reads", "Only #{count(person.reads, 'read')} for #{who}; slivar asks at least #{MIN_READS}.")
    end
    min_gq = son_x?(person) ? MIN_MALE_X_GQ : MIN_GQ
    return unless person.gq && person.gq < min_gq

    flag(READS, "#{person.role}_low_gq", "#{who.capitalize}'s genotype quality is #{person.gq}; slivar asks at least #{min_gq}.")
  end

  def son_x?(person) = @x && person.sex == "male"

  def read_site
    status = @site[:filter_status].to_s
    unless status.empty? || [ "PASS", "." ].include?(status)
      flag(SITE, "filtered", "The caller filtered it (FILTER #{status}).")
    end
    (@snv ? SNV_LIMITS : INDEL_LIMITS).each do |metric, comparison, limit, words|
      value = number(@site[metric])
      next unless value && value.public_send(comparison, limit)

      side = comparison == :< ? "below" : "above"
      flag(SITE, metric.to_s, "#{words} is #{value.round(2)}, #{side} GATK's hard-filter limit of #{limit} " \
                              "for #{@snv ? 'SNVs' : 'indels'}.")
    end
    vqslod = number(@site[:vqslod])
    if vqslod&.negative?
      flag(SITE, "vqslod", "VQSR scores it #{vqslod.round(2)} (VQSLOD below 0): closer to the caller's false calls than its true ones.")
    end
    if truthy(@site[:negative_train_site])
      flag(SITE, "negative_train_site", "VQSR used this site as an example of a false call (NEGATIVE_TRAIN_SITE).")
    end
    return unless @context["in_giab_difficult"] == true

    flag(SITE, "giab_difficult", "In a region GIAB lists as difficult for short reads (stratifications v3.6): " \
                                 "repeats, segmental duplications or low mappability.")
  end

  def flag(group, code, text) = @flags << { "group" => group, "code" => code, "text" => text }

  def person_json(person)
    { "role" => person.role, "name" => person.name, "zygosity" => person.zygosity, "gq" => person.gq,
      "ref" => person.reference_block? ? person.reads : person.ref, "alt" => person.alt_reads,
      "depth" => person.depth, "balance" => person.balance&.round(3), "reference_block" => person.reference_block? }
  end

  def site_json
    @site.slice(:filter_status, :qd, :fs, :sor, :mq, :mq_rank_sum, :read_pos_rank_sum, :vqslod, :negative_train_site)
         .transform_keys(&:to_s).compact.merge("in_giab_difficult" => @context["in_giab_difficult"]).compact
  end

  def number(value)
    Float(value.to_s, exception: false)&.then { |float| float.finite? ? float : nil }
  end

  def truthy(value) = [ true, "true", "1", 1 ].include?(value)

  def percent(fraction) = "#{(fraction * 100).round}%"

  def count(number, noun) = "#{number} #{noun}#{'s' unless number == 1}"
end
