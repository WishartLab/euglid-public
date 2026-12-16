class CreateGeneMetabolites < ActiveRecord::Migration[8.0]
  def change
    create_table :gene_metabolites, id: :uuid do |t|
      t.references :gene,       null: false, foreign_key: true, type: :uuid
      t.references :metabolite, null: false, foreign_key: true, type: :uuid
      t.string :rhea_id

      t.timestamps
    end

    add_index :gene_metabolites, [:gene_id, :metabolite_id], unique: true
    add_index :gene_metabolites, :rhea_id
  end
end
