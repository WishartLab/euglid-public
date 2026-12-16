# Every transcription factor CIS-BP lists for a genome's species, with its
# DNA-binding-domain family, from `regulatory:factors` (CisbpImporter). Keyed
# by the factor's NCBI Gene ID within the genome, like regulatory_motifs. It
# gives a family to factors JASPAR has no matrix for.
class CreateRegulatoryFactorFamilies < ActiveRecord::Migration[8.0]
  def change
    create_table :regulatory_factor_families do |t|
      t.references :genome, null: false, index: false, foreign_key: { on_delete: :cascade }
      t.bigint :ncbi_gene_id, null: false
      t.string :name, null: false
      t.string :family, null: false
      t.string :dbds
      t.string :motif_status, null: false
      t.string :source_id, null: false
      t.string :source_db, null: false
      t.timestamps
    end
    add_index :regulatory_factor_families, %i[genome_id ncbi_gene_id], unique: true, name: "idx_regulatory_factor_families_gene"
  end
end
