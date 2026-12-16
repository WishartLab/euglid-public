class CreateReferenceDataReleases < ActiveRecord::Migration[8.0]
  def change
    create_table :reference_data_releases do |t|
      t.string :source, null: false
      t.string :version
      t.string :sha256, null: false
      t.bigint :record_count, null: false
      t.datetime :imported_at, null: false
      t.timestamps
    end
    add_index :reference_data_releases, :source, unique: true
  end
end
