# The multi-pass filter cascade. A filter_set is a named, versioned, hashable
# definition (an expression tree evaluated to SQL); an analysis_pass is one
# application of a filter_set to a run at a given ordinal. Passes stack strict ->
# relaxed; each run_variant records the earliest pass that surfaced it
# (run_variants.first_pass_ordinal), so "which pass first showed this variant" is a
# stored fact and the methodology is reproducible.
class CreateVariantFilterModel < ActiveRecord::Migration[8.0]
  def change
    create_table :filter_sets do |t|
      t.string  :name,    null: false
      t.integer :version, null: false
      t.string  :definition_hash, null: false            # sha256 of the canonicalized definition
      t.jsonb   :definition,      null: false            # expression tree; see FilterSetEvaluator
      t.text    :description
      t.string  :author_user_id
      t.boolean :locked, default: false, null: false     # immutable once used by a completed run
      t.timestamps
    end
    add_index :filter_sets, :definition_hash
    add_index :filter_sets, [:name, :version], unique: true

    create_table :analysis_passes do |t|
      t.references :analysis_run, null: false, foreign_key: { on_delete: :cascade }
      t.references :filter_set,   null: false, foreign_key: true
      t.integer :ordinal, null: false                    # 1 = strictest
      t.string  :label                                   # "Strict", "Relaxed", "Splice-synonymous"
      t.integer :variant_count
      t.integer :new_variant_count                       # first surfaced at this ordinal
      t.datetime :evaluated_at
      t.timestamps
    end
    add_index :analysis_passes, [:analysis_run_id, :ordinal], unique: true
  end
end
