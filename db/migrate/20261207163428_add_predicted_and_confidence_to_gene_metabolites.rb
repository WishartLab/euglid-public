class AddPredictedAndConfidenceToGeneMetabolites < ActiveRecord::Migration[8.0]
  def change
    add_column :gene_metabolites, :predicted, :boolean
    add_column :gene_metabolites, :confidence, :string
  end
end
