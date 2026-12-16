# The GIN index over the whole of `allele_annotations.payload` cost every write
# and served no read.
#
# Every annotation batch inserts two rows per allele (the run's row and the cache
# row), and each one adds an entry to this index for every key and value in its
# payload. On a scratch copy of the table on production (2026-10-29), the
# database's share of writing one 25,000-allele batch was 4.5 s with the index
# and 1.9 s without it. At the time it was 5 GB and had been scanned nine times
# since statistics were reset on 2026-08-07, all of them by hand.
#
# No query in the application can use it. GIN serves the jsonb *operators*
# (`?`, `?|`, `@>`); the code calls `jsonb_exists` and `jsonb_exists_any`
# instead, because ActiveRecord would take `?` for a bind placeholder, and
# Postgres does not match a function call to an operator class. Every such query
# is also scoped to one run, which index_allele_annotations_on_analysis_run_id
# already serves.
#
# Dropped concurrently: the table is written by every annotation run.
class RemovePayloadIndexFromAlleleAnnotations < ActiveRecord::Migration[8.0]
  disable_ddl_transaction!

  def up
    remove_index :allele_annotations, name: "index_allele_annotations_on_payload",
                                      algorithm: :concurrently, if_exists: true
  end

  def down
    add_index :allele_annotations, :payload, using: :gin,
              name: "index_allele_annotations_on_payload",
              algorithm: :concurrently, if_not_exists: true
  end
end
