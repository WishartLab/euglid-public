class AddUniqueIndexToGenesTranscriptAccession < ActiveRecord::Migration[8.0]
  # Enforce at the DB level the natural key the ingester already dedups on:
  # one gene per (genome_id, transcript_accession). Partial because genes with
  # a NULL transcript_accession can't be keyed (and shouldn't collide).
  #
  # Remove duplicates FIRST or this CONCURRENTLY build fails and leaves an
  # INVALID index behind: run db/maintenance/dedup_genes.sql on the DB server.
  # That script creates this same index, so afterward this migration is a no-op
  # via if_not_exists.
  disable_ddl_transaction!

  def change
    add_index :genes, [ :genome_id, :transcript_accession ],
              unique: true,
              where: "transcript_accession IS NOT NULL",
              algorithm: :concurrently,
              if_not_exists: true,
              name: "index_genes_on_genome_id_transcript_accession_unique"
  end
end
