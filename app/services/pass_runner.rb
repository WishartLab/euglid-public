# Runs an ordered filter cascade over one run. Each pass is a FilterSet evaluated by
# FilterSetEvaluator; passes stack strict -> relaxed (ordinal 1 = strictest).
#
# For every run_variant it records the EARLIEST ordinal that surfaced it
# (run_variants.first_pass_ordinal) — the pass badge the UI shows — and per pass the
# total matched (variant_count) and how many it surfaced that no stricter pass did
# (new_variant_count). A pass that references a field the run lacks is recorded as
# not-evaluated (variant_count NULL, unavailable_fields populated) rather than counted
# as zero. Re-running resets prior pass state, so it is idempotent.
#
# **A run can carry more than one cascade.** An SV/CNV submission needs the CNV
# cascade and an SNV cascade over the same rows, and "pass 1" then names two
# different things — so every pass and every stamped variant records which cascade
# it came from. Re-running one cascade resets only its own state, so running the
# CNV cascade does not blank the SNV badges beside it.
class PassRunner
  def initialize(run)
    @run = run
  end

  # passes: [{ filter_set:, label? }] in strict -> relaxed order. `template` is the
  # FilterTemplates name they came from, and is what makes two cascades over one
  # run distinguishable. Returns the created AnalysisPass rows.
  # `payload_table:` is one a caller built for several cascades at once
  # (.payload_table_for) and drops itself; without one, this builds its own.
  def run!(passes, template: FilterTemplates::DEFAULT, payload_table: nil)
    reset!(template)
    table = payload_table || self.class.payload_table_for(@run, passes)
    passes.each_with_index.map do |pass, i|
      ordinal = i + 1
      fs = pass[:filter_set]
      result = FilterSetEvaluator.new(@run, fs.definition, payload_table: table).evaluate

      ap = @run.analysis_passes.create!(
        filter_set: fs, ordinal: ordinal, template: template,
        label: pass[:label].presence || fs.name,
        evaluated_at: Time.current, unavailable_fields: result.unavailable
      )
      stamp_counts(ap, ordinal, template, result) if result.evaluable?
      ap
    end
  ensure
    RunPayloads.drop_table(table) unless payload_table
  end

  # A run annotated in reference mode keeps its catalog fields in the shared
  # cache. Every pass would otherwise read each allele's own row and its base: on
  # GIAB's Han trio both cascades took 310 s that way, against 33 s for the
  # rare-disease passes with the fields on the run (2026-11-02). The keys all the
  # passes read are merged once into one narrow table instead, which they share:
  # 119 s for both cascades with a table each, about 66 s with one for both.
  def self.payload_table_for(run, passes)
    return nil unless RunPayloads.base_snapshot(run)

    keys = passes.flat_map { |pass| FilterSetEvaluator.payload_keys(run, pass[:filter_set].definition) }.uniq
    RunPayloads.payload_table!(run, keys) if keys.any?
  end

  private


  # Scoped to one cascade. Clearing the whole run would mean that running the CNV
  # cascade after the SNV one silently un-surfaced every SNV candidate — and
  # `enrichment_candidates` reads exactly that column, so the next evidence stage
  # would find nothing to enrich and report it as a real answer.
  def reset!(template)
    @run.analysis_passes.where(template: template).delete_all
    @run.run_variants.where(first_pass_template: template)
         .update_all(first_pass_ordinal: nil, first_pass_template: nil)
  end

  def stamp_counts(pass, ordinal, template, result)
    # Earliest pass wins, and that now extends across cascades: a variant already
    # claimed keeps its first claim. In practice they do not compete — an allele is
    # either a sequence variant or a copy-number call, and the two cascades filter
    # on fields only one of those carries — but if they ever did, the rule that
    # already governs passes within a cascade is the one to apply between them.
    #
    # The matched set stays in Postgres: an `UPDATE … WHERE id IN (subquery)`
    # rather than an id array round-tripped through Ruby (F13). `update_all`
    # returns the affected row count, so the two queries that used to be three —
    # pluck, count, update — are now a COUNT and an UPDATE, neither of which
    # grows a Ruby object per matching variant.
    new_count = RunVariant
      .where(first_pass_ordinal: nil)
      .where(id: result.relation.select("run_variants.id"))
      .update_all(first_pass_ordinal: ordinal, first_pass_template: template)

    pass.update!(variant_count: result.count, new_variant_count: new_count)
  end
end
