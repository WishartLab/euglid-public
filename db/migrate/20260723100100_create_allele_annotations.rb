# The annotation payload for a variant: consequence, frequency, predictors,
# conservation, and phenotype fields that the filter passes key on and the detail
# panel displays. Site QC lives on run_variants (typed, indexed); this is the
# long-tail annotation blob as jsonb so a lab's export can carry any columns
# without a migration per column.
#
# Keyed by (allele, analysis_run, source_key). For external-table ingest the values
# are properties of that specific submission (whatever gnomAD/ANNOVAR version the lab
# used), so they are scoped to the run rather than to a shared EUGLID release. When
# the native engine and versioned annotation_releases land (Stage D), a shared cache
# keyed by (allele, release) with analysis_run NULL joins the same table.
class CreateAlleleAnnotations < ActiveRecord::Migration[8.0]
  def change
    create_table :allele_annotations do |t|
      t.references :allele,       null: false, foreign_key: true
      t.references :analysis_run, foreign_key: { on_delete: :cascade }   # null = shared cache (native, later)
      t.string  :source_key,  null: false                # tcag_annovar | gnomad | dbnsfp | clinvar | ...
      t.string  :match_method                            # ingest | exact_allele | rsid | position
      t.jsonb   :payload, null: false, default: {}
      t.timestamps
    end
    add_index :allele_annotations, [:allele_id, :analysis_run_id, :source_key],
              unique: true, name: "idx_allele_annotations_unique"
    add_index :allele_annotations, :payload, using: :gin
  end
end
