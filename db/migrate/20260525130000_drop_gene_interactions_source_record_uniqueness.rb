class DropGeneInteractionsSourceRecordUniqueness < ActiveRecord::Migration[8.0]
  # The original schema treated (source_db, source_record_id) as the upsert
  # key, on the assumption that each upstream row was a distinct edge. In
  # practice TFLink (and other aggregators) emit multiple rows per TF→target
  # pair — one per detection method / PMID set — so the second buffered row
  # passes the (source_db, source_record_id) check but collides with
  # idx_gene_interactions_edge_unique. Collapse to one edge per
  # (source_gene_id, target_gene_id, source_db) by removing the source-record
  # uniqueness; ingester merges PMIDs/evidence in-memory before flushing.
  def change
    remove_index :gene_interactions, name: "idx_gene_interactions_source_uid"
    add_index :gene_interactions, [ :source_db, :source_record_id ],
              name: "idx_gene_interactions_source_lookup"
  end
end
