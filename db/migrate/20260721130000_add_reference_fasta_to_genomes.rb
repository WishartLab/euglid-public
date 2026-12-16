# Adds the on-disk reference-FASTA pointers to `genomes`.
#
# Background: chromosome nucleotide sequence currently lives in
# `chromosomes.sequence` (a TOASTed text column) — ~266 GB compressed in
# production, roughly half the whole database. It is dragged through every
# backup/replica, can't be randomly seeked (compressed TOAST decompresses from
# the start), and can't be handed to CLI tools (bcftools/samtools/snpEff need a
# file path). These columns let us point each genome at a bgzip'd, faidx-indexed
# reference FASTA on disk instead. See lib/tasks/reference_fasta.rake.
#
# This migration is additive and safe to run at any time. It does NOT remove the
# in-DB sequence — that happens later, deliberately, via
# 20260721140000_drop_chromosomes_sequence_column, only after every genome's
# FASTA has been exported and verified.
class AddReferenceFastaToGenomes < ActiveRecord::Migration[8.0]
  def change
    add_column :genomes, :reference_fasta_path, :string,
      comment: "Absolute path to the bgzip'd whole-genome reference FASTA (all contigs)."
    add_column :genomes, :reference_fai_path, :string,
      comment: "Absolute path to the samtools .fai index (the .gzi sits beside it)."
    add_column :genomes, :reference_fasta_md5, :string,
      comment: "MD5 of the bgzip'd FASTA file, for integrity/version-lock checks."

    # Lets `reference_fasta:export` skip already-done genomes cheaply on re-run.
    add_index :genomes, :reference_fasta_path,
      where: "reference_fasta_path IS NOT NULL",
      name: "index_genomes_on_reference_fasta_path"
  end
end
