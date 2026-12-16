# A run's research report: the variants a reviewer reports, with their evidence
# and a conclusion, drafted by one reviewer and approved by another, rendered as
# a PDF (docs/VARIANT_PIPELINE.md, "Case reports").
#
# One report per run; each version is drafted, submitted (its content frozen),
# then approved or returned. An approved version never changes: a correction is
# a new version with its reason, and the earlier ones stay.
class CreateCaseReports < ActiveRecord::Migration[8.0]
  def change
    create_table :case_reports do |t|
      t.references :analysis_run, null: false, foreign_key: { on_delete: :cascade }, index: { unique: true }
      t.string :created_by_user_id, null: false
      t.timestamps
    end

    create_table :case_report_versions do |t|
      t.references :case_report, null: false, foreign_key: { on_delete: :cascade }
      t.integer :number, null: false
      t.string :stage, null: false
      t.string :status, null: false, default: "draft"
      t.text :conclusion
      t.bigint :finding_allele_ids, array: true, default: [], null: false
      t.bigint :other_allele_ids, array: true, default: [], null: false
      t.text :amendment_reason
      t.jsonb :content
      t.string :content_sha256
      t.string :drafted_by_user_id, null: false
      t.datetime :submitted_at
      t.string :approved_by_user_id
      t.datetime :approved_at
      t.string :returned_by_user_id
      t.datetime :returned_at
      t.text :return_comment
      t.string :pdf_path
      t.string :pdf_sha256
      t.text :pdf_error
      t.timestamps
      t.index [ :case_report_id, :number ], unique: true
    end
    add_check_constraint :case_report_versions, "stage IN ('preliminary', 'final')", name: "case_report_versions_stage"
    add_check_constraint :case_report_versions, "status IN ('draft', 'submitted', 'returned', 'approved')",
                         name: "case_report_versions_status"
  end
end
