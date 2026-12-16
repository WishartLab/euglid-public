# Restricting an annotation stage to the alleles worth enriching.
#
# Shared by RunAnnotator's subclasses and by ClinvarRunAnnotator, which predates
# that base class and is not one of them. Both need the same rule and neither
# should own it.
module EnrichmentScoped
  private

  # Restrict a run_variants relation to what is worth enriching, unless the caller
  # asked for everything.
  #
  # Refuses rather than guesses when the cascade has not run. With no passes
  # evaluated, `first_pass_ordinal` is null everywhere and the candidate scope is
  # empty — indistinguishable from "the cascade surfaced nothing", and silently
  # annotating zero alleles while reporting success is the failure mode this
  # pipeline spends most of its design avoiding. An empty scope *after* a cascade
  # has run is a real answer and passes through.
  def enrichment_scope(relation)
    return relation if annotate_everything?

    unless run.analysis_passes.exists?
      raise RunAnnotator::PreflightError,
            "no filter cascade has been evaluated for run #{run.id}, so there are no " \
            "candidates to enrich — run `rake variants:run_passes RUN=#{run.id}` first, " \
            "or pass SCOPE=all to assess every allele"
    end

    relation.merge(RunVariant.enrichment_candidates)
  end

  # SCOPE=all restores the old behaviour for the cases that genuinely want it:
  # browsing every variant with evidence attached, or re-deriving a run whose
  # cascade is about to change.
  def annotate_everything?
    @annotate_everything ||= ENV["SCOPE"].to_s == "all"
  end

  # Clear this stage's fields across the whole run before it writes.
  #
  # AlleleAnnotationWriter retracts a stage's fields on every allele the stage
  # writes. Two cases escape it, and both leave a previous run's evidence standing
  # beside this one's:
  #
  #   * the allele left the enrichment scope. The scope shrinks routinely —
  #     tighten the cascade or the compound-het rule and yesterday's candidates
  #     stop being candidates.
  #   * the allele is still in scope but the stage now has nothing to say about
  #     it, so it is not in any patch. ACMG skips an assessment carrying no
  #     criteria rather than writing four empty keys onto every allele.
  #
  # Scoping the retraction to what left the scope covers only the first, which is
  # why this clears the run. It is not a corner case: restricting compound-het
  # partners to gene-disrupting consequences cut one run's candidates from 3,593
  # to 275, ACMG then scored 43 alleles, and 114 still carried `acmg_criteria` —
  # 38 of the 40 rows `variants:candidates` printed were TERT variants from the
  # previous derivation, ranked above every current result.
  #
  # Only this stage's declared fields, so stages still cannot erase each other.
  def retract_run_fields!(fields)
    return 0 if fields.blank?
    # With no cascade every first_pass_ordinal is null, enrichment_scope raises,
    # and the stage writes nothing back. Clearing first would strip the run bare
    # on the way to a refusal. The refusal is correct; this must not pre-empt it
    # destructively.
    return 0 unless annotate_everything? || run.analysis_passes.exists?

    quoted = fields.map { |f| ActiveRecord::Base.connection.quote(f.to_s) }.join(", ")
    # jsonb_exists_any is `?|` spelled as a function. The operator's `?` is a bind
    # placeholder to ActiveRecord and would be consumed before Postgres saw it.
    sql = <<~SQL.squish
      UPDATE allele_annotations
         SET payload = payload - ARRAY[#{quoted}]::text[], updated_at = :now
       WHERE analysis_run_id = :run_id
         AND source_key = :source_key
         AND jsonb_exists_any(payload, ARRAY[#{quoted}])
    SQL
    ActiveRecord::Base.connection.update(
      ApplicationRecord.sanitize_sql_array(
        [ sql, { now: Time.current, run_id: run.id, source_key: writer_source_key } ]
      )
    )
  end

  # Every enrichment-scoped stage writes as the native source today. Named rather
  # than inlined so a stage writing elsewhere overrides one method, not the SQL.
  def writer_source_key = AlleleAnnotation::NATIVE_SOURCE

  def each_allele_batch(scope = alleles, &block)
    scope.in_batches(of: ALLELE_BATCH_SIZE) { |relation| block.call(relation.to_a) }
  end
end
