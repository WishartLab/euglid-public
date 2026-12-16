# A submission of an unchanged sample input (config/sample_inputs.yml) opens the
# stored run of that sample instead of waiting for a worker (SampleReplay).
class AddSampleReplayToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :input_sample, :string,
               comment: "The sample input (config/sample_inputs.yml kind) whose file this upload is, byte for byte; null for any other file."
    add_column :jobs, :sample_stored, :boolean, default: false, null: false,
               comment: "The stored run of its input_sample: readable by anyone, kept past retention, and opened by unchanged sample submissions."
    add_reference :jobs, :replay_of, foreign_key: { to_table: :jobs, on_delete: :cascade },
                  comment: "The stored run this sample submission opened instead of running again."
    add_index :jobs, :input_sample, unique: true, where: "sample_stored", name: "index_jobs_one_stored_run_per_sample"
  end
end
