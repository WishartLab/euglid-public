class AddIndexToGeneMetabolitesGeneId < ActiveRecord::Migration[8.0]
  # gene_metabolites.gene_id -> genes is ON DELETE CASCADE but was unindexed
  # (only rhea_id had an index). Deleting genes — the dedup clean-up or
  # genomes:delete — therefore seq-scanned gene_metabolites once per deleted
  # row to enforce the cascade. Index it so those checks are index probes.
  disable_ddl_transaction!

  def change
    add_index :gene_metabolites, :gene_id,
              algorithm: :concurrently,
              if_not_exists: true,
              name: "index_gene_metabolites_on_gene_id"
  end
end
