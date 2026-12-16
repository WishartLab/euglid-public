class AddReferenceToGeneMetabolites < ActiveRecord::Migration[8.0]
  def change
    add_column :gene_metabolites, :reference, :string
  end
end
