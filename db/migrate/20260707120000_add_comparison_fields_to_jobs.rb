# Track-A submissions now compare the uploaded FASTA against their matched
# reference (minimap2). These columns record the sourmash similarity and the
# state of that background comparison. The cgview-comparative-v1 artifact itself
# lives on disk under the job's upload dir (data/uploads/<job_id>/comparison.json)
# and is served by Api::SubmissionsController — no path column needed.
class AddComparisonFieldsToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :similarity_score, :float
    add_column :jobs, :comparison_status, :string, default: "none", null: false
    add_column :jobs, :comparison_error, :text
  end
end
