# F14. A run-independent annotation cache, keyed on what produced it.
#
# `allele_annotations` has always allowed `analysis_run_id NULL` — the model has
# said "a shared native cache (analysis_run NULL) joins the same table later"
# since it was written. Nothing ever wrote one, and two things had to exist first.
#
# **The snapshot.** Every field in a native payload is a pure function of the
# allele *and the catalogs that were read*. Without recording which catalogs, a
# cached row outlives the data that produced it: rebuild gnomAD, and the next run
# is served frequencies from the old release with nothing to indicate it. The
# column is a fingerprint of the source set that answered, so a catalog change
# misses the cache rather than silently reusing it.
#
# **The partial unique index.** The existing unique index is
# (allele_id, analysis_run_id, source_key), and in PostgreSQL two NULLs are
# distinct — so it does not constrain cache rows at all, and the same allele could
# accumulate one cache row per insert. This index is what makes a cache row
# singular, and it is the only thing that does.
class AddCatalogSnapshotToAlleleAnnotations < ActiveRecord::Migration[8.0]
  # CREATE INDEX CONCURRENTLY cannot run inside a transaction. This table is the
  # one expected to reach hundreds of millions of rows, so a plain index build
  # would hold a write lock over the whole thing.
  disable_ddl_transaction!

  def change
    add_column :allele_annotations, :catalog_snapshot, :string

    add_index :allele_annotations,
              [ :allele_id, :source_key, :catalog_snapshot ],
              unique: true,
              where: "analysis_run_id IS NULL",
              name: "idx_allele_annotations_cache",
              algorithm: :concurrently

    # The lookup: given a batch of allele ids at one snapshot, which are cached.
    # Covered by the unique index above for (allele_id, source_key, snapshot)
    # order, so nothing further is needed — recorded here so the next reader does
    # not add a redundant one.
  end
end
