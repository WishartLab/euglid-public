# Whether the samples are related as the submitter declared them, read from
# somalier's pairwise relatedness (RelatednessRunAnnotator, receipt
# `tool_versions["_relatedness"]`; docs/VARIANT_PIPELINE.md, "The family check").
#
# Every de novo call, every parental origin and every phase taken from the
# parents rests on the declared mother and father being the proband's. A swapped
# sample or a declared father who is not the biological father turns a
# paternally inherited variant into a confident de novo, and PS2 into a strong
# criterion for it. So each declared relationship with the proband is checked
# against what the genotypes say, and a relationship that fails withholds the
# criteria that read it (AcmgEvidence, ClingenCnvScore) with the reason.
#
# somalier's two numbers decide. A parent and child share an allele at every
# site, so their IBS0 (sites where the two share none) is near zero and their
# relatedness near 0.5; full siblings are also near 0.5 but, sharing no allele
# by descent at a quarter of loci, carry IBS0 at a few percent of these common
# sites; unrelated people sit near 0 with IBS0 near 10%. The cut-offs below follow somalier's own guidance (relatedness
# 0.5 for first degree, IBS0 near 0 for parent and child) with a margin, and on
# the CEPH trio its parents read 0.505 and 0.502 with IBS0 at 0 and 2 of
# ~13,000 sites, and the two unrelated parents 0.012 with 1,332.
class FamilyCheck
  RECEIPT = "_relatedness".freeze

  # Fewer shared sites than this and the numbers are noise; reported, not judged.
  MIN_SITES = 1_000
  # Two samples this related are the same person (or identical twins).
  SAME_PERSON = 0.85
  # First degree, and the band a parent-child pair must fall in.
  FIRST_DEGREE = 0.35
  # A parent and child share an allele everywhere; more IBS0 than this is not one.
  PARENT_CHILD_MAX_IBS0 = 0.005
  # Below this, unrelated.
  UNRELATED = 0.1

  CONSISTENT = "consistent".freeze
  PROBLEM = "problem".freeze
  NOT_ASSESSED = "not_assessed".freeze

  PARENT_ROLES = [ Sample::MOTHER, Sample::FATHER ].freeze
  FIRST_DEGREE_ROLES = (PARENT_ROLES + [ Sample::SIBLING ]).freeze

  # Judges somalier's pairs against the declared roles. `samples` is
  # [[name, role]]; `pairs` are somalier's pairs.tsv rows. Returns the receipt's
  # family block: each declared relationship to the proband with its numbers and
  # verdict, the parents' own relationship, and any two samples that are one person.
  def self.judge(samples, pairs)
    role_of = samples.to_h
    proband = samples.find { |_, role| role == Sample::PROBAND }&.first
    by_pair = pairs.to_h { |pair| [ [ pair["sample_a"], pair["sample_b"] ].sort, pair ] }
    find = ->(a, b) { by_pair[[ a, b ].sort] }

    relationships = samples.filter_map do |name, role|
      next if name == proband || proband.nil? || !FIRST_DEGREE_ROLES.include?(role)

      pair = find.call(proband, name)
      next { "sample" => name, "role" => role, "verdict" => NOT_ASSESSED, "why" => "somalier compared no sites" } unless pair

      relationship(name, role, pair)
    end

    duplicates = pairs.filter_map do |pair|
      next unless pair["relatedness"].to_f >= SAME_PERSON && pair["n"].to_i >= MIN_SITES

      { "samples" => [ pair["sample_a"], pair["sample_b"] ], "relatedness" => pair["relatedness"] }
    end

    mother = samples.find { |_, role| role == Sample::MOTHER }&.first
    father = samples.find { |_, role| role == Sample::FATHER }&.first
    parents = (pair = mother && father && find.call(mother, father)) && parents_block(pair)

    problems = relationships.select { |r| r["verdict"] == PROBLEM }
    {
      "status" => problems.any? || duplicates.any? ? PROBLEM : CONSISTENT,
      "relationships" => relationships,
      "parents" => parents,
      "duplicates" => duplicates,
      "problems" => problems.map { |r| r["why"] } +
                    duplicates.map { |d| "#{d['samples'].join(' and ')} are the same person (relatedness #{d['relatedness']})" }
    }.compact
  end

  def self.relationship(name, role, pair)
    sites = pair["n"].to_i
    relatedness = pair["relatedness"].to_f
    ibs0 = sites.positive? ? pair["ibs0"].to_f / sites : nil
    numbers = { "relatedness" => relatedness, "ibs0" => pair["ibs0"].to_i, "sites" => sites,
                "ibs0_rate" => ibs0&.round(5) }
    stated = "somalier relatedness #{format('%.3f', relatedness)}, IBS0 at #{pair['ibs0'].to_i} of #{sites} sites"
    verdict, why =
      if sites < MIN_SITES
        [ NOT_ASSESSED, "too few shared sites to judge the #{role} (#{sites})" ]
      elsif relatedness >= SAME_PERSON
        [ PROBLEM, "the declared #{role} is the proband's own sample, or an identical twin (#{stated})" ]
      elsif relatedness < UNRELATED
        [ PROBLEM, "the declared #{role} is not related to the proband (#{stated})" ]
      elsif relatedness < FIRST_DEGREE
        [ PROBLEM, "the declared #{role} is related to the proband, but more distantly than a #{role} (#{stated})" ]
      elsif PARENT_ROLES.include?(role) && ibs0 > PARENT_CHILD_MAX_IBS0
        [ PROBLEM, "the declared #{role} is first-degree to the proband but not a parent: too many sites " \
                   "share no allele, as between siblings (#{stated})" ]
      else
        [ CONSISTENT, "the declared #{role} is the proband's #{role} (#{stated})" ]
      end
    { "sample" => name, "role" => role, "verdict" => verdict, "why" => why }.merge(numbers)
  end

  # Related parents make a recessive cause more likely; reported, never a failure.
  def self.parents_block(pair)
    relatedness = pair["relatedness"].to_f
    { "relatedness" => relatedness, "sites" => pair["n"].to_i,
      "related" => pair["n"].to_i >= MIN_SITES && relatedness >= UNRELATED }
  end

  def initialize(run)
    @receipt = run.tool_versions.to_h[RECEIPT]
  end

  def assessed? = @receipt.is_a?(Hash) && @receipt["status"] == "complete" && family.present?

  def family = @receipt.to_h["family"]

  # The sentence saying why the declared relationship with `role` fails, or nil
  # when it holds or was not checked. `role` is "mother", "father" or a sample
  # name for any other relative.
  def problem_for(role_or_name)
    return nil unless assessed?

    Array(family["relationships"]).find do |r|
      r["verdict"] == PROBLEM && (r["role"] == role_or_name || r["sample"] == role_or_name)
    end&.fetch("why")
  end

  # The first parental problem, which is what de novo and parental phase rest on.
  def parent_problem = PARENT_ROLES.lazy.filter_map { |role| problem_for(role) }.first

  # Per-allele context for AcmgEvidence (RunFamily#contexts_for): the parents
  # and relatives that fail, and the parents the genotypes confirm, which is
  # what ClinGen's de novo recommendation calls confirmed parental relationships.
  def context
    return nil unless assessed?

    relationships = Array(family["relationships"])
    problems = relationships.select { |r| r["verdict"] == PROBLEM }
    { "parents" => problems.select { |r| PARENT_ROLES.include?(r["role"]) }.to_h { |r| [ r["role"], r["why"] ] },
      "relatives" => problems.to_h { |r| [ r["sample"], r["why"] ] },
      "confirmed" => relationships.select { |r| r["verdict"] == CONSISTENT && PARENT_ROLES.include?(r["role"]) }
                                  .map { |r| r["role"] }.sort }
  end
end
