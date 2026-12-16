# Turns a run annotated before reference mode, whose own rows are full copies of
# its cached annotations, into one that reads them from the cache (RunPayloads),
# and removes the copies.
#
# What a reader sees must not change, so the run's merged payload (base || own)
# has to equal its old row for every allele:
#
# * a row identical to its cache row is deleted;
# * a row holding every key of its cache row and more (evidence, a SOURCES= pass)
#   keeps only the keys whose values differ;
# * candidates' rows are left whole, as the evidence stages expect them.
#
# A cache row with a key the run's row lacks would make the merged payload gain a
# field, so the run is refused outright if it has one. On GIAB's two trios and
# the published example none did (2026-11-02); 98.7-99.95% of rows were identical.
#
# The base is recorded before anything is removed, so a reader in between, or an
# interrupted run, sees the old row over the base, which is the old row.
class RunAnnotationCompactor
  class Error < StandardError; end

  SOURCE = RunPayloads::SOURCE
  BATCH = 100_000

  Survey = Data.define(:rows, :no_base, :identical, :extra_keys, :base_has_more, :candidates)

  attr_reader :snapshot

  def initialize(run, snapshot: nil)
    @run = run
    @snapshot = snapshot.presence || run.tool_versions.to_h.dig("_annotate", "cache", "snapshot")
  end

  # Counts only; writes nothing.
  def survey
    raise Error, "run #{@run.id} names no cache snapshot; pass SNAPSHOT=" if @snapshot.blank?

    sql = <<~SQL.squish
      SELECT count(*),
             count(*) FILTER (WHERE b.allele_id IS NULL),
             count(*) FILTER (WHERE b.allele_id IS NOT NULL AND o.payload = b.payload),
             count(*) FILTER (WHERE b.allele_id IS NOT NULL AND o.payload <> b.payload AND #{SUPERSET}),
             count(*) FILTER (WHERE b.allele_id IS NOT NULL AND NOT #{SUPERSET})
        FROM allele_annotations o
        #{BASE_JOIN}
       WHERE o.analysis_run_id = :run_id AND o.source_key = :source
    SQL
    counts = connection.select_rows(sanitize(sql)).first.map(&:to_i)
    Survey.new(*counts, candidate_ids.size)
  end

  # Returns { "deleted" => n, "stripped" => n } and leaves the run reading its base.
  def compact!
    if (current = RunPayloads.base_snapshot(@run)) && current != @snapshot
      raise Error, "run #{@run.id} already reads base #{current}, not #{@snapshot}"
    end

    survey = self.survey
    if survey.base_has_more.positive?
      raise Error, "#{survey.base_has_more} of run #{@run.id}'s rows lack keys their cache row has; " \
                   "reading the base under them would add fields, so the run is left as it is"
    end

    record_base!
    deleted = 0
    stripped = 0
    with_candidates_table do
      each_range do |low, high|
        binds = { low: low, high: high }
        deleted += connection.exec_delete(sanitize(DELETE_IDENTICAL, binds))
        stripped += connection.exec_update(sanitize(STRIP_SUPERSET, binds))
        deleted += connection.exec_delete(sanitize(DELETE_EMPTIED, binds))
      end
    end
    { "deleted" => deleted, "stripped" => stripped }
  end

  # Every key of the cache row is on the run's row.
  SUPERSET = "NOT EXISTS (SELECT 1 FROM jsonb_object_keys(b.payload) k WHERE NOT jsonb_exists(o.payload, k))".freeze

  BASE_JOIN = <<~SQL.squish.freeze
    LEFT JOIN allele_annotations b
           ON b.allele_id = o.allele_id AND b.analysis_run_id IS NULL
          AND b.source_key = o.source_key AND b.catalog_snapshot = :snapshot
  SQL

  # Candidates are excluded through a keyed table, not `NOT IN (list)`: PostgreSQL
  # 14 tests a NOT IN list element by element for every row, and with run 11's
  # 5,373 candidates that took the first attempt 25 minutes for a quarter of one
  # run's rows (2026-11-02).
  CANDIDATES = "compact_keep".freeze

  RANGE = <<~SQL.squish.freeze
    o.analysis_run_id = :run_id AND o.source_key = :source
    AND o.allele_id >= :low AND o.allele_id < :high
    AND NOT EXISTS (SELECT 1 FROM #{CANDIDATES} k WHERE k.allele_id = o.allele_id)
  SQL

  DELETE_IDENTICAL = <<~SQL.squish.freeze
    DELETE FROM allele_annotations o USING allele_annotations b
     WHERE #{RANGE}
       AND b.allele_id = o.allele_id AND b.analysis_run_id IS NULL
       AND b.source_key = o.source_key AND b.catalog_snapshot = :snapshot
       AND o.payload = b.payload
  SQL

  STRIP_SUPERSET = <<~SQL.squish.freeze
    UPDATE allele_annotations o
       SET payload = (SELECT COALESCE(jsonb_object_agg(e.key, e.value), '{}'::jsonb)
                        FROM jsonb_each(o.payload) e
                       WHERE NOT (jsonb_exists(b.payload, e.key) AND b.payload -> e.key = e.value)),
           updated_at = now()
      FROM allele_annotations b
     WHERE #{RANGE}
       AND b.allele_id = o.allele_id AND b.analysis_run_id IS NULL
       AND b.source_key = o.source_key AND b.catalog_snapshot = :snapshot
       AND o.payload <> b.payload AND #{SUPERSET}
  SQL

  DELETE_EMPTIED = <<~SQL.squish.freeze
    DELETE FROM allele_annotations o WHERE #{RANGE} AND o.payload = '{}'::jsonb
  SQL

  private

  def record_base!
    @run.reload
    versions = @run.tool_versions.to_h.deep_dup
    versions[RunPayloads::BASE_KEY] = { "snapshot" => @snapshot, "recorded_at" => Time.current.utc.iso8601,
                                        "compacted" => true }
    @run.update!(tool_versions: versions)
  end

  def each_range
    low, high = AlleleAnnotation.where(analysis_run_id: @run.id, source_key: SOURCE)
                                .pick(Arel.sql("min(allele_id), max(allele_id)"))
    return if low.nil?

    (low..high).step(BATCH) { |start| yield start, start + BATCH }
  end

  def with_candidates_table
    connection.execute("CREATE TEMP TABLE #{CANDIDATES} (allele_id bigint PRIMARY KEY)")
    connection.execute("INSERT INTO #{CANDIDATES} " +
                       @run.run_variants.merge(RunVariant.enrichment_candidates).select(:allele_id).to_sql)
    connection.execute("ANALYZE #{CANDIDATES}")
    yield
  ensure
    connection.execute("DROP TABLE IF EXISTS #{CANDIDATES}")
  end

  # Left whole: the evidence stages read and patch these rows.
  def candidate_ids
    @candidate_ids ||= @run.run_variants.merge(RunVariant.enrichment_candidates).pluck(:allele_id)
  end

  def sanitize(sql, extra = {})
    binds = { run_id: @run.id, source: SOURCE, snapshot: @snapshot }
    ApplicationRecord.sanitize_sql_array([ sql, binds.merge(extra) ])
  end

  def connection = ActiveRecord::Base.connection
end
