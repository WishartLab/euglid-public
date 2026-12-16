class AddReferenceDetailsToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :reference_details, :jsonb, default: {}, null: false
  end
end
