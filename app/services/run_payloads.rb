# A native run's annotation payload, read as one thing although it is stored in
# two layers.
#
# **The base** is the shared annotation cache: rows with `analysis_run_id NULL`,
# one per allele per catalog snapshot. A run annotated in reference mode (see
# RemoteRunAnnotator) records the snapshot it was annotated against under
# `tool_versions["_annotation_base"]` and stores its catalog fields nowhere else.
#
# **The run's own rows** hold what is particular to the run: the evidence stages'
# fields, a partial re-annotation (SOURCES=spliceai), and anything a batch could
# not cache. Where both layers have a key, the run's own wins, which is what jsonb
# `base || own` means and what a re-annotation layered on top requires.
#
# Before this, every run carried a full copy of its cached annotations: 7.2
# million rows and about 8 GB for a whole-genome trio, on a database disk that
# cannot grow, and a cached trio spent 16 minutes copying them (2026-10-30).
#
# A run with no base (everything annotated before 2026-11-02, every annotated
# table) reads its own rows exactly as before: each helper here degrades to the
# single layer.
module RunPayloads
  SOURCE = AlleleAnnotation::NATIVE_SOURCE
  BASE_KEY = "_annotation_base".freeze

  module_function

  # The snapshot the run's catalog fields live under, or nil.
  def base_snapshot(run)
    return nil unless run.annotation_provider == AnalysisRun::PROVIDER_NATIVE

    run.tool_versions.to_h.dig(BASE_KEY, "snapshot").presence
  end

  # `LEFT JOIN` of the base row onto a relation that has `allele_column`, or nil
  # when the run has no base. Callers that join it read fields through
  # #field_sql with the same alias.
  def base_join_sql(run, base_alias, allele_column)
    snapshot = base_snapshot(run)
    return nil unless snapshot

    ApplicationRecord.sanitize_sql_array([ <<~SQL.squish, { source: SOURCE, snapshot: snapshot } ])
      LEFT JOIN allele_annotations #{base_alias}
             ON #{base_alias}.allele_id = #{allele_column}
            AND #{base_alias}.analysis_run_id IS NULL
            AND #{base_alias}.source_key = :source
            AND #{base_alias}.catalog_snapshot = :snapshot
    SQL
  end

  # The same join for SQL that is sanitized with named binds afterwards: the
  # snapshot ("v1:a67f…") must not be inlined there, since `:a67f…` inside the
  # literal would read as a bind. Pair with #base_binds.
  def base_join_template(base_alias, allele_column)
    <<~SQL.squish
      LEFT JOIN allele_annotations #{base_alias}
             ON #{base_alias}.allele_id = #{allele_column}
            AND #{base_alias}.analysis_run_id IS NULL
            AND #{base_alias}.source_key = :base_source
            AND #{base_alias}.catalog_snapshot = :base_snapshot
    SQL
  end

  def base_binds(run) = { base_source: SOURCE, base_snapshot: base_snapshot(run) }

  # One payload key as text: the run's own row when it has the key, else the
  # base's. Per key rather than `base || own` whole: the cascade reads a handful
  # of keys from each of millions of alleles, and building a merged document for
  # every one would cost more than the join. `jsonb_exists` is strict, so an
  # allele with no row of its own falls through to the base.
  def field_sql(own_alias, base_alias, quoted_key)
    own = "#{own_alias}.payload ->> #{quoted_key}"
    return "(#{own})" unless base_alias

    "(CASE WHEN jsonb_exists(#{own_alias}.payload, #{quoted_key}) THEN #{own} " \
      "ELSE #{base_alias}.payload ->> #{quoted_key} END)"
  end

  # A session-temporary table of (allele_id, payload) holding, for every allele of
  # the run, the merged value of each of `keys` and nothing else. The cascade reads
  # a few keys of each of millions of alleles in several passes; joining each
  # allele's own row and its base once, here, instead of once per pass is what
  # keeps it near its old speed. Values are text, as #field_sql reads them, which
  # is all FilterSetEvaluator does with them. The caller drops it (#drop_table).
  def payload_table!(run, keys)
    name = "run_payloads_#{run.id}_#{SecureRandom.hex(4)}"
    connection = ActiveRecord::Base.connection
    pairs = keys.map do |key|
      quoted = connection.quote(key)
      "#{quoted}, #{field_sql('aa', 'aab', quoted)}"
    end
    sql = <<~SQL.squish
      CREATE TEMP TABLE #{name} AS
      SELECT rv.allele_id, jsonb_strip_nulls(jsonb_build_object(#{pairs.join(', ')})) AS payload
        FROM run_variants rv
        LEFT JOIN allele_annotations aa
               ON aa.allele_id = rv.allele_id AND aa.analysis_run_id = rv.analysis_run_id
              AND aa.source_key = :base_source
        #{base_join_template('aab', 'rv.allele_id')}
       WHERE rv.analysis_run_id = :run_id
    SQL
    connection.execute(ApplicationRecord.sanitize_sql_array([ sql, { run_id: run.id, **base_binds(run) } ]))
    connection.execute("CREATE UNIQUE INDEX ON #{name} (allele_id)")
    connection.execute("ANALYZE #{name}")
    name
  end

  def drop_table(name)
    ActiveRecord::Base.connection.execute("DROP TABLE IF EXISTS #{name}") if name
  end

  # {allele_id => payload}, merged, for the alleles a page or an export shows.
  def fetch(run, allele_ids, source_key: SOURCE)
    own = AlleleAnnotation.where(analysis_run_id: run.id, allele_id: allele_ids, source_key: source_key)
                          .pluck(:allele_id, :payload).to_h
    snapshot = base_snapshot(run) if source_key == SOURCE
    return own unless snapshot

    base = AlleleAnnotation.where(analysis_run_id: nil, source_key: SOURCE, catalog_snapshot: snapshot,
                                  allele_id: allele_ids).pluck(:allele_id, :payload).to_h
    (base.keys | own.keys).index_with { |id| base.fetch(id, {}).merge(own.fetch(id, {})) }
  end

  # Writes the base payload of each allele in `run_variants` (a relation over the
  # run's run_variants) into the run's own row, under whatever the row already
  # holds. The evidence stages read and patch the run's own rows, so this is what
  # lets them run unchanged: it is called for their scope, the candidates, a few
  # thousand rows rather than the run's millions. Idempotent.
  def materialize!(run, run_variants)
    snapshot = base_snapshot(run)
    return 0 unless snapshot

    sql = <<~SQL.squish
      INSERT INTO allele_annotations
        (allele_id, analysis_run_id, source_key, match_method, payload, created_at, updated_at)
      SELECT base.allele_id, :run_id, :source, :match, base.payload, now(), now()
        FROM allele_annotations base
       WHERE base.analysis_run_id IS NULL AND base.source_key = :source
         AND base.catalog_snapshot = :snapshot
         AND base.allele_id IN (SCOPED_ALLELES)
      ON CONFLICT (allele_id, analysis_run_id, source_key)
      DO UPDATE SET payload = excluded.payload || allele_annotations.payload,
                    updated_at = excluded.updated_at
    SQL
    binds = { run_id: run.id, source: SOURCE, match: AlleleAnnotation::MATCH_EXACT_NORMALIZED, snapshot: snapshot }
    # The scope's own SQL goes in after the binds are applied: it is already
    # quoted, and a `:word` inside one of its literals would read as a bind.
    statement = ApplicationRecord.sanitize_sql_array([ sql, binds ])
                                 .sub("SCOPED_ALLELES") { run_variants.select(:allele_id).to_sql }
    ActiveRecord::Base.connection.exec_update(statement)
  end
end
