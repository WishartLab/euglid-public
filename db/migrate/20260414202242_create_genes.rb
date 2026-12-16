class CreateGenes < ActiveRecord::Migration[8.0]
  def change
    create_table :genes, id: :uuid do |t|
      t.references :genome,     null: false, foreign_key: true, type: :uuid
      t.references :chromosome,              foreign_key: true, type: :uuid
      t.string  :name
      t.text    :gene_function
      t.string  :transcript_accession
      t.string  :protein_accession
      t.string  :chromosome_accession
      t.string  :genome_accession
      t.integer :gene_id
      t.string  :symbol
      t.string  :gene_type
      t.string  :locus_tag
      t.integer :start
      t.integer :stop
      t.string  :orientation
      t.text    :nucleotide_sequence
      t.text    :protein_sequence

      # Protein calculations
      t.float   :molecular_weight
      t.string  :gc_content
      t.string  :gc_skew
      t.float   :theoretical_pi
      t.float   :uv_absorbance
      t.string  :cysteine_content
      t.string  :methionine_content
      t.string  :cys_met_ratio
      t.string  :tryptophan_content
      t.string  :tyrosine_content
      t.string  :tryp_tyr_ratio

      # Gene Ontology — three separate JSONB columns (replaces Django JSONField on MySQL)
      t.jsonb   :go_biological_processes, default: {}
      t.jsonb   :go_cellular_components,  default: {}
      t.jsonb   :go_molecular_functions,  default: {}
      t.boolean :gene_placed, default: false

      # UniProt enrichment
      t.string  :uniprot_accession
      t.text    :protein_name_full
      t.text    :gene_synonyms, array: true, default: []
      t.text    :keywords,      array: true, default: []
      t.jsonb   :pathway,              default: {}
      t.jsonb   :catalytic_activity,   default: {}
      t.text    :subunit_structure
      t.text    :tissue_specificity
      t.jsonb   :disease_association,  default: {}
      t.jsonb   :subcellular_location, default: {}
      t.jsonb   :protein_families,     default: {}
      t.jsonb   :domains,              default: {}
      t.jsonb   :active_sites,         default: {}
      t.jsonb   :binding_sites,        default: {}
      t.jsonb   :transmembrane_regions, default: {}
      t.jsonb   :signal_peptide,       default: {}
      t.text    :pdb_ids,       array: true, default: []
      t.text    :interpro_ids,  array: true, default: []
      t.text    :pfam_ids,      array: true, default: []
      t.text    :ec_numbers,    array: true, default: []
      t.string  :protein_existence

      t.timestamps
    end

    add_index :genes, :gene_id
    add_index :genes, :symbol
    add_index :genes, :locus_tag
    add_index :genes, :uniprot_accession
    add_index :genes, :transcript_accession
    add_index :genes, :protein_accession
    add_index :genes, :chromosome_accession
    add_index :genes, :genome_accession
    add_index :genes, :gene_synonyms,          using: :gin
    add_index :genes, :keywords,               using: :gin
    add_index :genes, :go_biological_processes, using: :gin
    add_index :genes, :go_cellular_components,  using: :gin
    add_index :genes, :go_molecular_functions,  using: :gin
  end
end
