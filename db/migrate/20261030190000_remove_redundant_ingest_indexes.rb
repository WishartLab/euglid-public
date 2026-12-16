# Three single-column indexes that a composite index already covers, on the two
# tables every ingest writes most.
#
# Each is the leading column of an index that stays:
#   variant_calls (analysis_run_id)  <- (analysis_run_id, allele_id)
#   variant_calls (sample_id)        <- (sample_id, allele_id), the unique key
#   run_variants  (analysis_run_id)  <- (analysis_run_id, allele_id), the unique key
# so every query, and every foreign-key check when a run or sample is deleted,
# that used one can use the other. Meanwhile every row an ingest writes has to
# update all of them. A whole-genome trio writes 21 million variant_calls and 7
# million run_variants; together these three came to 1 GB on production
# (2026-10-30).
#
# Dropped concurrently: both tables are read by every results page.
class RemoveRedundantIngestIndexes < ActiveRecord::Migration[8.0]
  disable_ddl_transaction!

  def up
    remove_index :variant_calls, name: "index_variant_calls_on_analysis_run_id", algorithm: :concurrently, if_exists: true
    remove_index :variant_calls, name: "index_variant_calls_on_sample_id", algorithm: :concurrently, if_exists: true
    remove_index :run_variants, name: "index_run_variants_on_analysis_run_id", algorithm: :concurrently, if_exists: true
  end

  def down
    add_index :variant_calls, :analysis_run_id, name: "index_variant_calls_on_analysis_run_id",
                                                algorithm: :concurrently, if_not_exists: true
    add_index :variant_calls, :sample_id, name: "index_variant_calls_on_sample_id",
                                          algorithm: :concurrently, if_not_exists: true
    add_index :run_variants, :analysis_run_id, name: "index_run_variants_on_analysis_run_id",
                                               algorithm: :concurrently, if_not_exists: true
  end
end
