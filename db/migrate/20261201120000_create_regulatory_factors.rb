# Transcription-factor data for the regulation gene view (docs/ARCHITECTURE.md,
# "Regulatory network explorer"): JASPAR motifs with their TF class and family,
# and TFLink binding sites. Rows are keyed by the factor's NCBI Gene ID within
# the genome, not by genes.id, so a gene-record refresh that replaces gene rows
# leaves them attached; `regulatory:factors` rebuilds a genome's rows.
class CreateRegulatoryFactors < ActiveRecord::Migration[8.0]
  def change
    create_table :regulatory_motifs do |t|
      t.references :genome, null: false, index: false, foreign_key: { on_delete: :cascade }
      t.bigint :ncbi_gene_id, null: false
      t.string :matrix_id, null: false
      t.string :name, null: false
      t.string :tf_class
      t.string :tf_family
      t.integer :matrix_taxon_ids, array: true, default: [], null: false
      t.string :matched_by, null: false
      t.jsonb :pfm, null: false
      t.timestamps
    end
    add_index :regulatory_motifs, %i[genome_id ncbi_gene_id matrix_id], unique: true, name: "idx_regulatory_motifs_gene_matrix"

    create_table :regulatory_binding_sites do |t|
      t.references :genome, null: false, index: false, foreign_key: { on_delete: :cascade }
      t.bigint :ncbi_gene_id, null: false
      t.string :chromosome_accession, null: false
      t.integer :start, null: false
      t.integer :stop, null: false
      t.string :strand
      t.string :source_db, null: false
      t.string :method
      t.string :external_id
      t.timestamps
    end
    add_index :regulatory_binding_sites, %i[genome_id ncbi_gene_id], name: "idx_binding_sites_genome_factor"
    add_index :regulatory_binding_sites, %i[genome_id chromosome_accession start], name: "idx_binding_sites_genome_locus"
  end
end
