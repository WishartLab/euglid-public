# The key a gene row is upserted on: one row per (genome, contig, GeneID).
#
# It replaces the unique index on (genome_id, transcript_accession), which is
# the wrong key once a row describes a locus: a pseudoautosomal gene has a locus
# on X and on Y whose representative transcripts share one accession, so that
# index would refuse the Y row that this key requires.
#
# Built concurrently: `genes` is 63 GB on production and serves the gene card
# while the index builds. Run after DedupeGenesByLocus, which removes the rows
# that would violate it.
class IndexGenesByLocus < ActiveRecord::Migration[8.0]
  disable_ddl_transaction!

  def up
    add_index :genes, [ :genome_id, :chromosome_accession, :gene_id ],
              unique: true, name: "index_genes_on_genome_contig_gene_id",
              algorithm: :concurrently, if_not_exists: true
    remove_index :genes, name: "index_genes_on_genome_id_transcript_accession_unique",
                         algorithm: :concurrently, if_exists: true
  end

  def down
    add_index :genes, [ :genome_id, :transcript_accession ],
              unique: true, where: "transcript_accession IS NOT NULL",
              name: "index_genes_on_genome_id_transcript_accession_unique",
              algorithm: :concurrently, if_not_exists: true
    remove_index :genes, name: "index_genes_on_genome_contig_gene_id",
                         algorithm: :concurrently, if_exists: true
  end
end
