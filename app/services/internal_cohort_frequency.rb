# How often this pipeline's own accumulated runs carry an allele (E8).
#
# The direct analogue of the published `erds_50percOverlap` /
# `cnvnator_50percOverlap` — the frequency of a variant in the lab's own sequenced
# samples — and the reason those filters exist: a variant recurring across a
# lab's own cases is more often an artifact of that lab's pipeline than a rare
# event, and no population database can tell you that.
#
# **Counts only, never itemised.** The count and the denominator are exposed; which
# runs or samples carry the allele is not, and there is no code path that would
# return it. Internal frequency means one submitter's genomes inform another's
# filtering, and a count is the least disclosive form that still answers the
# question.
#
# **A small cohort is refused, not reported.** In a database of three samples, "one
# other sample carries this" identifies a person. Below MIN_COHORT the whole stage
# declines and the fields report unavailable — which the cascade already renders as
# NOT EVALUATED rather than as a frequency of zero.
#
# **A person is a sample name, which is a proxy and not an identity.** Two runs of
# NA12878 are one genome and count once. Two unrelated submitters who both call
# their proband `SAMPLE1` are two genomes and count once, which undercounts — the
# error runs toward refusing to report rather than toward reporting about fewer
# people than the floor allows, and that is the direction to be wrong in. A stable
# individual identifier across submissions would fix it and does not exist yet.
class InternalCohortFrequency
  # Samples, not runs. A trio is one submission and three genomes, and it is
  # genomes that make a denominator.
  MIN_COHORT = Integer(ENV.fetch("INTERNAL_COHORT_MIN_SAMPLES", 20))

  # Carrying it, in the sense a frequency means. A hom_ref call is a sample that
  # was looked at and did not have it; missing is a sample nobody could call.
  CARRIER_ZYGOSITIES = [ VariantCall::HET, VariantCall::HOM_ALT, VariantCall::HEMI ].freeze

  def initialize(run)
    @run = run
  end

  # Every genome in every *other* run that actually loaded data. The run being
  # annotated is excluded, and that is not a detail: with itself included, a
  # variant private to this proband counts 1/N instead of 0/N-1 — it would look
  # like the rarest thing in the cohort rather than like something the cohort has
  # never seen.
  #
  # Counted from `samples` against each run's own load receipt, not by a DISTINCT
  # over `variant_calls`. The denominator is "genomes this pipeline has data for",
  # and variant_calls is tens of millions of rows on one trio — a distinct scan of
  # it to produce a single integer would be the slowest thing in the stage.
  #
  # **Distinct by name, because rows are not people.** Every ingest writes new
  # `samples` rows, so re-ingesting one trio seven times used to make a cohort of
  # twenty-one. That is not a drifting frequency, it is the disclosure floor being
  # defeated: the stage would start reporting counts about three people while
  # believing it had twenty. Counting distinct names makes a re-ingest idempotent
  # here, and the numerator counts the same way so the two stay comparable.
  def cohort_size
    @cohort_size ||= Sample.joins(:analysis_run)
                           .where.not(analysis_run_id: @run.id)
                           .where("analysis_runs.records_loaded > 0")
                           .distinct
                           .count(:name)
  end

  def usable? = cohort_size >= MIN_COHORT

  def refusal
    "the internal cohort holds #{cohort_size} sample(s) from other runs, below the " \
      "#{MIN_COHORT} needed before a count stops identifying the people in it. " \
      "Internal frequency reports unavailable rather than a number nobody should read."
  end

  # allele_id => carrier count, for the alleles asked about. One grouped query,
  # not one per allele: a candidate list is thousands of rows and this is the
  # kind of lookup that quietly becomes the slowest stage in the pipeline.
  def counts_for(allele_ids)
    return {} if allele_ids.empty?

    VariantCall
      .joins(:sample)
      .where(allele_id: allele_ids, zygosity: CARRIER_ZYGOSITIES)
      .where.not(analysis_run_id: @run.id)
      .group(:allele_id)
      .distinct
      .count("samples.name")
  end
end
