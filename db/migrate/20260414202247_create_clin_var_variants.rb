class CreateClinVarVariants < ActiveRecord::Migration[8.0]
  def change
    create_table :clin_var_variants, id: :uuid do |t|
      # Variant coordinates
      t.string  :chrom, null: false
      t.integer :pos,   null: false
      t.string  :ref,   null: false
      t.string  :alt,   null: false

      # ClinVar identifiers
      t.integer :variation_id, null: false
      t.integer :allele_id
      t.string  :rs_id, default: ""

      # Clinical annotation (from VCF INFO fields)
      t.string  :clinical_significance, null: false
      t.text    :conflicting_significance, default: ""
      t.string  :review_status, default: ""
      t.text    :disease_names, default: ""
      t.text    :disease_db_ids, default: ""
      t.string  :gene_info, default: ""
      t.string  :molecular_consequence, default: ""
      t.string  :variant_type, default: ""
      t.string  :variant_type_so, default: ""
      t.string  :origin, default: ""
      t.text    :hgvs, default: ""
      t.text    :other_identifiers, default: ""

      # Population allele frequencies
      t.float   :af_esp
      t.float   :af_exac
      t.float   :af_tgp

      t.datetime :imported_at, null: false, default: -> { "CURRENT_TIMESTAMP" }
      t.timestamps
    end

    add_index :clin_var_variants, :variation_id, unique: true
    add_index :clin_var_variants, :rs_id
    add_index :clin_var_variants, :clinical_significance
    add_index :clin_var_variants, [:chrom, :pos, :ref, :alt],
              name: "idx_clinvar_chrom_pos_ref_alt", unique: true
    add_index :clin_var_variants, [:chrom, :pos],
              name: "idx_clinvar_chrom_pos"
  end
end
