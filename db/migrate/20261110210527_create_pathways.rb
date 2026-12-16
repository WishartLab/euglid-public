class CreatePathways < ActiveRecord::Migration[8.0]
  def change
    create_table :pathways do |t|
      t.string :pathwhiz_id
      t.string :smpdb_id
      t.string :name

      t.timestamps
    end
  end
end
