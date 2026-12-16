class AddReferenceToMetabolomes < ActiveRecord::Migration[8.0]
  def change
    add_column :metabolomes, :reference, :string
  end
end
