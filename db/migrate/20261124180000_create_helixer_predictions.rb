# One Helixer de novo prediction per FASTA submission (HelixerPrediction;
# docs/FASTA_PIPELINE.md, "Helixer gene prediction"). Its own row rather than
# columns on jobs: the prediction starts with the comparison but ends on its own
# clock, and a job completes without waiting for it.
class CreateHelixerPredictions < ActiveRecord::Migration[8.0]
  def change
    create_table :helixer_predictions do |t|
      t.references :job, null: false, index: { unique: true }, foreign_key: { on_delete: :cascade }
      t.string :state, null: false, default: "running"
      t.string :lineage, comment: "Helixer lineage model chosen from the reference's NCBI lineage."
      t.text :lineage_basis
      t.text :reason, comment: "Why it is not needed, declined, unavailable, failed or cancelled, in words for the submitter."
      t.text :error_detail, comment: "Raw diagnostic of a failure. Admin-only."
      t.integer :attempt, null: false, default: 1
      t.string :step
      t.integer :queue_ahead, comment: "Predictions ahead of this one on the GPU host while it waits there."
      t.jsonb :summary, null: false, default: {}
      t.jsonb :run, null: false, default: {}, comment: "helixer.run.json: build, model, GPU, parameters, run time."
      t.datetime :running_since, comment: "When the GPU host first reported it running."
      t.datetime :finished_at
      t.datetime :comparison_released_at, comment: "When the comparison stopped reading the upload."
      t.datetime :unreachable_since, comment: "Since when the GPU or pipeline host has not answered."
      t.timestamps
      t.check_constraint "state IN ('running', 'completed', 'not_needed', 'declined', 'unavailable', 'failed', 'cancelled')",
                         name: "helixer_predictions_state_check"
    end
    add_index :helixer_predictions, :state, where: "state = 'running'", name: "index_helixer_predictions_running"
  end
end
