class CreateChromosomes < ActiveRecord::Migration[8.0]
  def change
    create_table :chromosomes, id: :uuid do |t|
      t.references :genome, foreign_key: true, type: :uuid
      t.string  :chr_accession
      t.string  :genome_accession
      t.text    :sequence
      t.bigint  :sequence_length
      t.bigint  :adenine_count
      t.bigint  :cytosine_count
      t.bigint  :thymine_count
      t.bigint  :guanine_count

      t.timestamps
    end

    add_index :chromosomes, :chr_accession, unique: true
    add_index :chromosomes, :genome_accession
  end
end
