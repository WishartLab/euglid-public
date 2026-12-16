class CreateJobs < ActiveRecord::Migration[8.0]
  def change
    create_enum :job_type,        ["reference", "file", "vcf_file"]
    create_enum :job_status,      ["pending", "queued", "running", "completed", "failed", "cancelled"]
    create_enum :annotation_mode, ["reference", "abinitio"]

    create_table :jobs, id: :uuid, primary_key: :job_id do |t|
      t.enum    :job_type, enum_type: :job_type, null: false
      t.enum    :status,   enum_type: :job_status, null: false, default: "pending"
      t.string  :current_step
      t.integer :progress, default: 0
      t.string  :reference_species_id
      t.string  :reference_accession
      t.enum    :annotation_mode, enum_type: :annotation_mode
      t.string  :genome_filename
      t.string  :genome_file_path
      t.string  :rnaseq_filename
      t.string  :rnaseq_file_path
      t.string  :result_accession
      t.text    :error_message
      t.string  :user_id
      t.string  :ip_address
      t.datetime :started_at
      t.datetime :completed_at

      t.timestamps
    end

    add_index :jobs, :status
    add_index :jobs, :user_id
  end
end
