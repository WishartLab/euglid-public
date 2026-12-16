# Merges link-out identifiers from NCBI's gene reports into a genome's
# `genes.xrefs`, for rows built before the gene-record pass kept them.
#
# `xrefs` is the bioservice's `/process/gene-xrefs` answer: GeneID (string) =>
# {database => id}, where the databases are the gene's nomenclature authority
# (SGD, MGI, FLYBASE, ZFIN, VGNC, ...), `Ensembl` and `NCBI Ortholog`. What a
# row already holds wins: those keys came from its own GFF3 Dbxref, and a
# report never overwrites them. Every row of a GeneID gets the same IDs, so a
# pseudoautosomal gene's X and Y rows link alike.
#
# One UPDATE per batch, joined through jsonb_to_recordset, touching only rows
# whose map actually changes: a genome with nothing new rewrites nothing.
class GeneXrefMerger
  Result = Struct.new(:genes_with_xrefs, :rows_updated, keyword_init: true) do
    def to_h = super.transform_keys(&:to_s)
  end

  BATCH = 5_000

  def initialize(genome, xrefs)
    @genome = genome
    @xrefs = (xrefs || {}).select { |gene_id, ids| gene_id.to_s.match?(/\A\d+\z/) && ids.is_a?(Hash) && ids.any? }
  end

  def merge!
    updated = 0
    @xrefs.each_slice(BATCH) do |slice|
      payload = slice.map { |gene_id, ids| { gene_id: gene_id.to_i, ids: ids.transform_values(&:to_s) } }
      updated += Gene.connection.exec_update(Gene.sanitize_sql_array([ <<~SQL, payload.to_json, @genome.id ]))
        UPDATE genes
           SET xrefs = data.ids || COALESCE(genes.xrefs, '{}'::jsonb),
               updated_at = NOW()
          FROM jsonb_to_recordset(CAST(? AS jsonb)) AS data(gene_id bigint, ids jsonb)
         WHERE genes.genome_id = ?
           AND genes.gene_id = data.gene_id
           AND genes.xrefs IS DISTINCT FROM (data.ids || COALESCE(genes.xrefs, '{}'::jsonb))
      SQL
    end
    Result.new(genes_with_xrefs: @xrefs.size, rows_updated: updated)
  end
end
