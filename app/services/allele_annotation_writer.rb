# Materializes every native source into one run-scoped payload row. Keeping a
# single row is part of the filter SQL contract: an AND over gnomAD and
# consequence fields must observe both fields on the same joined row.
#
# The merge happens *in Postgres* via the jsonb `||` operator rather than by
# reading the row into Ruby and merging there. That matters for two reasons:
# it is one round trip instead of two, and it is atomic — two annotation stages
# patching disjoint keys on the same allele cannot lose each other's writes.
# Serial stages would tolerate read-modify-write; parallel ones would not, and
# the failure mode is a silently incomplete payload rather than a raised error.
#
# `||` is a shallow merge with the incoming patch winning, which is exactly the
# semantics the previous `existing.payload.merge(patch)` had.
#
# **`||` cannot remove a key**, and that is not a detail. A stage that re-runs and
# no longer asserts a field leaves the old value standing: on the first real CNV
# run, two calls kept a population frequency of 1.0 from a previous pass after the
# rule producing it was fixed and the source stopped emitting the field at all.
# The filters read that field. So a writer may be told which fields its stage
# **owns**, and those are dropped before the patch merges — the stage's fields on
# that allele then say exactly what the stage just said, and nothing about what it
# used to say. Other stages' fields are untouched, which is why `owns` is the
# stage's declared FIELDS rather than the whole payload.
#
# On the constructor rather than on `merge!`, because ownership is a property of
# the stage and not of a batch — and because a keyword on `merge!` would silently
# reinterpret every existing `merge!(id => {...})` call site as keyword arguments
# under Ruby 3.4 and raise. It did, in a threaded spec whose rows then escaped the
# test transaction.
class AlleleAnnotationWriter
  BATCH_SIZE = 2_000

  # idx_allele_annotations_unique is a unique *index*, not a table constraint,
  # so the conflict arbiter is inferred from its column list.
  RUN_CONFLICT = "(allele_id, analysis_run_id, source_key)".freeze

  MERGE = "payload = allele_annotations.payload || excluded.payload, " \
          "updated_at = excluded.updated_at".freeze

  # Each slice goes to Postgres as ONE JSON parameter that jsonb_to_recordset
  # expands, rather than through upsert_all. upsert_all builds the same statement
  # in Ruby, casting and quoting every value into the SQL text: on production
  # (2026-10-29) that took 4.1 s per 25,000 rows, twice per annotation batch
  # (run rows here, cache rows in AnnotationCache), and was two thirds of the
  # whole write. Encoding the slice as one document takes 0.25 s. The encoder is
  # ActiveSupport's, the one the jsonb column type uses, so what is stored is
  # what upsert_all stored.
  #
  # Every value is a bind, so the statement text is the same for every call with
  # the same conflict clause and is prepared once per connection.
  def self.bulk_upsert!(patches, run_id:, source_key:, conflict:, on_duplicate:, catalog_snapshot: nil)
    return 0 if patches.blank?

    sql = <<~SQL.squish
      INSERT INTO allele_annotations
        (allele_id, analysis_run_id, source_key, catalog_snapshot, match_method, payload, created_at, updated_at)
      SELECT r.allele_id, $2::bigint, $3::varchar, $4::varchar, $5::varchar, r.payload, $6::timestamp, $6::timestamp
        FROM jsonb_to_recordset($1::jsonb) AS r(allele_id bigint, payload jsonb)
      ON CONFLICT #{conflict} DO UPDATE SET #{on_duplicate}
    SQL
    connection = AlleleAnnotation.connection
    now = Time.current
    written = 0
    patches.to_a.each_slice(BATCH_SIZE) do |slice|
      document = ActiveSupport::JSON.encode(slice.map { |allele_id, payload| { allele_id: allele_id, payload: payload } })
      binds = [ document, run_id, source_key, catalog_snapshot, AlleleAnnotation::MATCH_EXACT_NORMALIZED, now ]
      written += connection.exec_update(sql, "AlleleAnnotation Bulk Upsert", binds)
    end
    written
  end

  # `owns` names the fields this stage is responsible for. They are removed from
  # the stored payload before each patch is applied, so a field the stage no longer
  # asserts disappears instead of persisting from a previous run.
  #
  # Only alleles present in a patch are touched — an upsert reaches no other row.
  # A stage that stops matching an allele *entirely* therefore still leaves its old
  # fields there, and a stage that needs to retract those has to include the allele
  # with whatever it does still have to say.
  def initialize(run, source_key: AlleleAnnotation::NATIVE_SOURCE, owns: nil)
    @run = run
    @source_key = source_key
    @on_duplicate = duplicate_clause(owns)
  end

  def merge!(patches)
    return if patches.blank?

    self.class.bulk_upsert!(patches, run_id: @run.id, source_key: @source_key,
                                     conflict: RUN_CONFLICT, on_duplicate: @on_duplicate)
    nil
  end

  private

  def duplicate_clause(owns)
    fields = Array(owns).map(&:to_s).uniq
    return MERGE if fields.empty?

    # jsonb minus a text[] drops those keys. Quoted through the connection rather
    # than interpolated: these are constants today, and a field list assembled
    # from a service response tomorrow.
    list = fields.map { |field| ActiveRecord::Base.connection.quote(field) }.join(", ")
    "payload = (allele_annotations.payload - ARRAY[#{list}]::text[]) || excluded.payload, " \
      "updated_at = excluded.updated_at"
  end
end
