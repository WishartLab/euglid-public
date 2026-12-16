class CreateReferenceAnnotationEvidence < ActiveRecord::Migration[8.0]
  def change
    create_table :reference_terms do |t|
      t.string :ontology, null: false
      t.string :term_id, null: false
      t.text :name
      t.text :definition
      t.string :synonyms, array: true, default: [], null: false
      t.string :xrefs, array: true, default: [], null: false
      t.jsonb :payload, default: {}, null: false
      t.timestamps
    end
    add_index :reference_terms, %i[ontology term_id], unique: true
    add_index :reference_terms, :xrefs, using: :gin

    create_table :reference_evidence_records do |t|
      t.string :source, null: false
      t.string :record_key, null: false
      t.string :gene_symbol
      t.string :gene_id
      t.string :disease_id
      t.string :phenotype_id
      t.string :classification
      t.string :inheritance
      t.bigint :variation_id
      t.jsonb :payload, default: {}, null: false
      t.timestamps
    end
    add_index :reference_evidence_records, %i[source record_key], unique: true,
              name: "idx_reference_evidence_source_key"
    add_index :reference_evidence_records, %i[gene_symbol source],
              where: "gene_symbol IS NOT NULL"
    add_index :reference_evidence_records, %i[variation_id source],
              where: "variation_id IS NOT NULL"
    add_index :reference_evidence_records, :disease_id,
              where: "disease_id IS NOT NULL"
    add_index :reference_evidence_records, :phenotype_id,
              where: "phenotype_id IS NOT NULL"
  end
end
