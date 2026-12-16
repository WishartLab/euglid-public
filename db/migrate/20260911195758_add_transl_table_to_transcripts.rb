# NCBI GFF3 CDS rows carry `transl_table` for genes that do not use the
# standard genetic code (mitochondrial, plastid). The FASTA submission
# pipeline needs it to check a projected coding sequence for an intact reading
# frame; nil means the gene-structure pass predates this column, and callers
# treat that as the standard table.
class AddTranslTableToTranscripts < ActiveRecord::Migration[8.0]
  def change
    add_column :transcripts, :transl_table, :integer,
               comment: "NCBI genetic code id from the GFF3 CDS rows; nil = not recorded (assume 1)"
  end
end
