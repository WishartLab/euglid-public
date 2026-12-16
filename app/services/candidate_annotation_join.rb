# The LEFT JOIN from `run_variants` to this run's annotation payload, in one place.
#
# Two things now read the payload while scoping a candidate list — the
# classification buckets ([`VariantClassificationFilter`]) and the evidence sort
# ([`CandidateRanking`]) — and both can be active on one request. Rails composes
# `joins` with `joins_values |= args`, a set union: the *byte-identical* string
# joined twice adds one join, and two differently-spelled equivalents add two, the
# second of which collides on the `vcf_ann` alias and fails the query outright.
#
# So the string is built here and nowhere else, and every caller gets the same one.
#
# **LEFT, not INNER.** An allele with no annotation row still has to reach the CASE
# that files it under `unclassified`, and still has to be counted and sorted. An
# INNER join would silently drop exactly the variants nothing could say anything
# about — the population a reviewer most needs to see, and the one this pipeline
# refuses to report as benign.
#
# **`NATIVE_SOURCE`, deliberately.** Every enrichment stage — ClinVar, gene
# evidence, phenotype match, the ACMG suggester — writes under that key whichever
# producer filled the tables, so the sort and the legend read the same row. An
# annotated-table run additionally carries its ingest-time catalog columns under
# the profile's own key; those are reachable from a filter cascade
# (`FilterSetEvaluator` resolves the key by provider) and are *not* reachable from
# the frequency term of the sort. `CandidateRanking.availability` reports that
# rather than ranking a run on a column it cannot see.
#
# **And the base.** A run annotated in reference mode keeps its catalog fields
# (gnomAD's frequencies among them, which the sort reads) in the shared cache, so
# a second LEFT JOIN brings in that row as `vcf_base`, and keys are read through
# #field. A run with no base joins `ON FALSE`, which the planner reduces to
# nothing: the constants that read keys can then name both aliases whatever the
# run.
module CandidateAnnotationJoin
  ALIAS = "vcf_ann".freeze
  BASE_ALIAS = "vcf_base".freeze

  module_function

  def apply(scope, run)
    scope.joins(sql(run))
  end

  def sql(run)
    own = ApplicationRecord.sanitize_sql_array(
      [ <<~SQL, { run_id: run.id, source: AlleleAnnotation::NATIVE_SOURCE } ]
        LEFT JOIN allele_annotations #{ALIAS}
               ON #{ALIAS}.allele_id = run_variants.allele_id
              AND #{ALIAS}.analysis_run_id = :run_id
              AND #{ALIAS}.source_key = :source
      SQL
    )
    base = RunPayloads.base_join_sql(run, BASE_ALIAS, "run_variants.allele_id") ||
           "LEFT JOIN allele_annotations #{BASE_ALIAS} ON FALSE"
    "#{own} #{base}"
  end

  # One payload key as text, from the run's own row or its base.
  def field(quoted_key) = RunPayloads.field_sql(ALIAS, BASE_ALIAS, quoted_key)
end
