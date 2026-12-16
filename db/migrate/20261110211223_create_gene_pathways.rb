class CreateGenePathways < ActiveRecord::Migration[8.0]
  def change
    create_table :gene_pathways do |t|
      t.references :gene, null: false, foreign_key: true, index: false
      t.references :pathway, null: false, foreign_key: true

      t.timestamps

      t.index [:gene_id, :pathway_id], unique: true
    end
  end
end
