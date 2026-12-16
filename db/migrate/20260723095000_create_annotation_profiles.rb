# Versioned column map for external annotated tables (TCAG TSV, other labs, CNV
# caller output). Auto-detected by column_signature (a hash of the sorted header),
# so a lab's export is added as data, not code, and survives the lab changing its
# format. `mapping` says, per source column: which canonical field it fills, its
# type, and its role (locus | site_qc | genotype | annotation | sample_meta |
# ignore). Columns with no mapping entry land in run_variants.extra — never dropped.
class CreateAnnotationProfiles < ActiveRecord::Migration[8.0]
  def change
    create_table :annotation_profiles do |t|
      t.string  :key,     null: false                    # tcag_annovar
      t.integer :version, null: false
      t.string  :column_signature, null: false           # hash of the sorted header
      t.jsonb   :mapping, null: false                    # source column -> {field, type, role, sample_field?}
      t.text    :notes
      t.timestamps
    end
    add_index :annotation_profiles, [:key, :version], unique: true
    add_index :annotation_profiles, :column_signature
  end
end
