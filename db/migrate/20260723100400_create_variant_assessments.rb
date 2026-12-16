# The researcher's own classification. EUGLID computes nothing — it records the
# human's call (tier + ACMG criteria codes + rationale + author) with immutable
# history via `supersedes`. This is what produces the study's eTable 2 directly and
# seeds internal knowledge reuse (a later case surfaces the lab's prior call on the
# same allele). Scoped to a run, or run-agnostic (analysis_run NULL) for a standing
# lab-wide assessment of an allele.
class CreateVariantAssessments < ActiveRecord::Migration[8.0]
  def change
    create_table :variant_assessments do |t|
      t.references :allele,       null: false, foreign_key: true
      t.references :analysis_run, foreign_key: { on_delete: :nullify }   # null = standing, lab-wide
      t.string  :classification, null: false             # pathogenic|likely_pathogenic|vus|likely_benign|benign
      t.string  :criteria, array: true, default: [], null: false  # PS2, PM2, PP3, PVS1, BP1 ... analyst-entered
      t.string  :condition
      t.string  :inheritance_asserted
      t.text    :rationale
      t.string  :author_user_id, null: false
      t.references :supersedes, foreign_key: { to_table: :variant_assessments }
      t.datetime :asserted_at, null: false
      t.timestamps
    end
    add_index :variant_assessments, [:allele_id, :asserted_at]
  end
end
