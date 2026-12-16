class CreateMetabolites < ActiveRecord::Migration[8.0]
  def change
    create_table :metabolites, id: :uuid do |t|
      t.string  :euklid_id, null: false
      t.string  :chebi_id
      t.string  :hmdb_id
      t.text    :name
      t.boolean :export, null: false, default: true
      t.text    :description
      t.string  :cas
      t.string  :state
      t.text    :smiles
      t.string  :formula
      t.text    :inchi
      t.string  :inchikey
      t.text    :iupac
      t.string  :logp
      t.string  :pka
      t.decimal :average_mass, precision: 9, scale: 2
      t.decimal :mono_mass,    precision: 9, scale: 2
      t.string  :alogps_solubility
      t.string  :alogps_logp
      t.string  :acceptor_count
      t.string  :donor_count
      t.string  :rotatable_bond_count
      t.string  :polar_surface_area
      t.string  :refractivity
      t.string  :polarizability
      t.string  :traditional_iupac
      t.integer :formal_charge
      t.string  :physiological_charge
      t.string  :pka_strongest_acidic
      t.string  :pka_strongest_basic

      t.timestamps
    end

    add_index :metabolites, :euklid_id, unique: true
    add_index :metabolites, :chebi_id
    add_index :metabolites, :hmdb_id
    add_index :metabolites, :inchikey
  end
end
