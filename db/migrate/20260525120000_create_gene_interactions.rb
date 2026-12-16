class CreateGeneInteractions < ActiveRecord::Migration[8.0]
  def change
    create_enum :gene_interaction_type,       %w[activates represses binds]
    create_enum :gene_interaction_confidence, %w[high medium low]

    create_table :gene_interactions do |t|
      t.references :source_gene, null: false,
                                 foreign_key: { to_table: :genes, on_delete: :cascade }
      t.references :target_gene, null: false,
                                 foreign_key: { to_table: :genes, on_delete: :cascade }
      t.references :genome,      null: false,
                                 foreign_key: { on_delete: :cascade }

      t.enum :interaction_type, enum_type: :gene_interaction_type,       null: false
      t.enum :confidence,       enum_type: :gene_interaction_confidence, null: false

      t.string :source_db,        null: false
      t.string :source_record_id, null: false
      t.text   :evidence
      t.text   :pubmed_ids, array: true, default: []

      t.timestamps
    end

    add_check_constraint :gene_interactions,
                         "source_gene_id <> target_gene_id",
                         name: "gene_interactions_no_self_loops"

    add_index :gene_interactions, %i[genome_id source_gene_id],
              name: "idx_gene_interactions_genome_source"
    add_index :gene_interactions, %i[genome_id target_gene_id],
              name: "idx_gene_interactions_genome_target"
    add_index :gene_interactions, %i[genome_id interaction_type confidence],
              name: "idx_gene_interactions_genome_type_conf"
    add_index :gene_interactions, %i[source_db source_record_id],
              unique: true,
              name: "idx_gene_interactions_source_uid"
    add_index :gene_interactions, %i[source_gene_id target_gene_id source_db],
              unique: true,
              name: "idx_gene_interactions_edge_unique"
  end
end
