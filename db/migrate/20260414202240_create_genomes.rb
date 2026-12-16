class CreateGenomes < ActiveRecord::Migration[8.0]
  def change
    create_table :genomes, id: :uuid do |t|
      t.string  :accession_number, null: false
      t.string  :paired_accession
      t.string  :status
      t.text    :message
      t.text    :error_msg
      t.jsonb   :cgview_json
      t.string  :cgview_json_path
      t.string  :similarity_tsv_path
      t.string  :sourmash_signature_path
      t.integer :organism_id
      t.string  :genome_name
      t.string  :common_name
      t.string  :sequence_length
      t.bigint  :adenine_count
      t.bigint  :cytosine_count
      t.bigint  :thymine_count
      t.bigint  :guanine_count
      t.bigint  :nucleotide_count
      t.bigint  :genes
      t.integer :chromosome_count
      t.bigint  :protein_count
      t.bigint  :protein_coding
      t.bigint  :non_coding
      t.bigint  :pseudogene
      t.bigint  :other_genes
      t.string  :busco_score
      t.string  :kingdom
      t.string  :phylum
      t.string  :class_name
      t.string  :order_name
      t.string  :family
      t.string  :genus
      t.string  :species
      t.string  :proteome_id
      t.string  :taxon_mnemonic
      t.text    :taxonomic_lineage

      t.timestamps
    end

    add_index :genomes, :accession_number, unique: true
    add_index :genomes, :kingdom
    add_index :genomes, :phylum
    add_index :genomes, :class_name
    add_index :genomes, :order_name
    add_index :genomes, :family
    add_index :genomes, :genus
    add_index :genomes, :species
  end
end
