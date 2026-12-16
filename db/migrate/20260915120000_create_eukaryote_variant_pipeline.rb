class CreateEukaryoteVariantPipeline < ActiveRecord::Migration[8.0]
  def change
    add_enum_value :job_type, "eukaryote_vcf"

    create_table :variant_reference_bundles do |t|
      t.references :genome, null: false, foreign_key: true
      t.string :assembly_accession, null: false
      t.string :annotation_release, null: false
      t.string :status, null: false, default: "preparing"
      t.string :manifest_path
      t.string :digest
      t.jsonb :preparation, null: false, default: {}
      t.jsonb :metadata, null: false, default: {}
      t.text :error_message
      t.timestamps
    end
    add_index :variant_reference_bundles, :digest, unique: true
    add_check_constraint :variant_reference_bundles,
                         "status IN ('preparing', 'building', 'ready', 'failed', 'retired')",
                         name: "variant_bundle_status"
    add_reference :jobs, :variant_reference_bundle, foreign_key: true
    add_column :jobs, :eukaryote_options, :jsonb, null: false, default: {}
    add_column :jobs, :variant_manifest_path, :string

    create_table :eukaryote_variant_selections do |t|
      t.references :job, null: false, foreign_key: { on_delete: :cascade }
      t.string :filter_digest, null: false
      t.jsonb :filters, null: false, default: {}
      t.string :status, null: false, default: "queued"
      t.string :manifest_path
      t.text :error_message
      t.timestamps
    end
    add_index :eukaryote_variant_selections, [ :job_id, :filter_digest ], unique: true,
              name: "index_eukaryote_selections_on_job_and_digest"
    add_check_constraint :eukaryote_variant_selections,
                         "status IN ('queued', 'running', 'completed', 'failed')",
                         name: "eukaryote_selection_status"
  end
end
