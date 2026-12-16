# The FASTA form's "Don't send my genome to Hugging Face": Helixer, which runs
# there, is then not run on the submission (HelixerPrediction.start!).
class AddHelixerOptOutToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :helixer_opt_out, :boolean, default: false, null: false,
               comment: "The submitter asked that this genome not be sent to Hugging Face, so Helixer is not run on it."
  end
end
