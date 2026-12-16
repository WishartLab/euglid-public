class CreateTranscripts < ActiveRecord::Migration[8.0]
  def change
    # One row per transcript parsed out of an assembly's NCBI GFF3, holding the
    # exon/intron structure that the `genes` table cannot represent (a Gene row
    # carries a single start/stop, and its unique index on
    # (genome_id, transcript_accession) already collapses a gene to one
    # transcript).
    #
    # NAMING: `gene_id` here is the Rails foreign key to `genes.id`. The NCBI
    # integer gene identifier — which the `genes` table confusingly stores in
    # its own `gene_id` column — is `ncbi_gene_id` on this table. They are not
    # the same value; joins must not mix them up.
    #
    # Exon/CDS/UTR ranges are stored as jsonb arrays of `[start, stop]` pairs,
    # 1-based inclusive exactly as GFF3 gives them, which is the shape CGView's
    # `Feature.locations` consumes. A fully normalized `exons` table would be
    # ~1.6M rows for human alone; the array keeps ingest and the windowed
    # viewer query to one row per transcript.
    create_table :transcripts do |t|
      t.bigint :genome_id, null: false
      t.bigint :gene_id
      t.bigint :chromosome_id

      t.string :genome_accession
      t.string :chromosome_accession, null: false

      # Stable biological identifiers (Dbxref / transcript_id / protein_id).
      t.string :transcript_accession
      t.string :protein_accession
      t.string :ncbi_gene_id
      t.string :gene_symbol
      t.string :locus_tag

      # Release-specific GFF3 graph IDs. Kept because they are the only key
      # that makes a re-ingest of the same annotation release idempotent; they
      # are NOT stable across releases, so never join on them long-term.
      t.string :transcript_gff_id
      t.string :gene_gff_id

      t.string :feature_type
      t.string :gene_biotype
      t.text   :product

      t.integer :start, null: false
      t.integer :stop,  null: false
      t.string  :orientation

      t.jsonb :exons,      default: [], null: false
      t.jsonb :cds,        default: [], null: false
      t.jsonb :utr5,       default: [], null: false
      t.jsonb :utr3,       default: [], null: false
      t.jsonb :cds_phases, default: [], null: false

      t.integer :exon_count,   default: 0, null: false
      t.integer :coding_start
      t.integer :coding_stop

      t.boolean :pseudo,            default: false, null: false
      t.boolean :partial,           default: false, null: false
      # The single isoform the map draws for its gene: MANE Select, else
      # RefSeq Select, else longest CDS, else longest exon span.
      t.boolean :is_representative, default: false, null: false

      t.text :tags, array: true, default: []

      t.timestamps
    end

    add_index :transcripts, :genome_id
    add_index :transcripts, :gene_id
    add_index :transcripts, :chromosome_id
    add_index :transcripts, :transcript_accession
    add_index :transcripts, :protein_accession
    add_index :transcripts, :ncbi_gene_id
    add_index :transcripts, :gene_symbol

    # Idempotent re-ingest key: a GFF3 ID is unique within one annotation
    # release, so re-running the same build upserts instead of duplicating.
    add_index :transcripts, [ :genome_id, :transcript_gff_id ],
              unique: true, name: "index_transcripts_on_genome_gff_id_unique"

    # The viewer's windowed query is
    #   WHERE chromosome_accession = ? AND start <= ? AND stop >= ?
    # restricted to representatives. The partial index keeps it off the
    # non-representative isoforms, which is most of the table for human.
    add_index :transcripts, [ :chromosome_accession, :start, :stop ],
              name: "index_transcripts_on_contig_range"
    add_index :transcripts, [ :chromosome_accession, :start, :stop ],
              where: "is_representative", name: "index_transcripts_on_contig_range_representative"
  end
end
