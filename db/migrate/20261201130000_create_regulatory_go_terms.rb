# GO biological processes shared by a transcription factor's targets, from
# `regulatory:go_terms` (goatools, bioservice/scripts/regulon_go_enrichment.py).
# Keyed by the factor's NCBI Gene ID within the genome, like regulatory_motifs.
class CreateRegulatoryGoTerms < ActiveRecord::Migration[8.0]
  def change
    create_table :regulatory_go_terms do |t|
      t.references :genome, null: false, index: false, foreign_key: { on_delete: :cascade }
      t.bigint :ncbi_gene_id, null: false
      t.string :go_id, null: false
      t.string :name, null: false
      t.integer :targets_with_term, null: false
      t.integer :targets_tested, null: false
      t.integer :genes_with_term, null: false
      t.integer :genes_tested, null: false
      t.float :fold, null: false
      t.float :p_adjusted, null: false
      t.timestamps
    end
    add_index :regulatory_go_terms, %i[genome_id ncbi_gene_id p_adjusted], name: "idx_regulatory_go_terms_factor"
  end
end
