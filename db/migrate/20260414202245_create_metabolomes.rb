class CreateMetabolomes < ActiveRecord::Migration[8.0]
  def change
    create_table :metabolomes, id: :uuid do |t|
      t.references :genome,     null: false, foreign_key: true, type: :uuid
      t.references :metabolite, null: false, foreign_key: true, type: :uuid

      t.timestamps
    end

    add_index :metabolomes, [:genome_id, :metabolite_id], unique: true
  end
end
