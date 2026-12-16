class AddPredictedAndConfidenceToMetabolomes < ActiveRecord::Migration[8.0]
  def change
    add_column :metabolomes, :predicted, :boolean
    add_column :metabolomes, :confidence, :string
  end
end
