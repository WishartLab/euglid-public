# Removes `genes` rows a rebuild no longer produces, moving what points at them
# to the row that replaces them first.
#
# gene_interactions and gene_metabolites cascade on delete, so deleting a stale
# row would silently drop its regulatory edges and metabolite links even when
# the same gene is still there under a new row (a human gene whose only row sat
# on a T2T contig, rebuilt on its GRCh38 contig). Each stale row maps to its
# replacement, or to nil when the gene has gone from the annotation and its
# links go with it. An edge the replacement already has is the same edge twice
# and is dropped rather than moved, which the edge's unique index requires; so
# is a metabolite link it already has, and an edge that would join it to itself.
#
# The same statements, frozen, are in db/migrate/*_dedupe_genes_by_locus.rb.
class GeneRowRetirement
  Result = Struct.new(:deleted, :repointed, :interactions_dropped, keyword_init: true)

  # `mapping` is { stale_gene_row_id => replacement_row_id or nil }.
  def self.retire!(mapping)
    return Result.new(deleted: 0, repointed: 0, interactions_dropped: 0) if mapping.empty?

    connection = ActiveRecord::Base.connection
    Gene.transaction do
      # Inside a caller's transaction ON COMMIT DROP waits for its commit, so a
      # second call in the same transaction would find the table still there.
      connection.execute("DROP TABLE IF EXISTS gene_retirements")
      connection.execute("CREATE TEMP TABLE gene_retirements (stale_id bigint PRIMARY KEY, keep_id bigint) ON COMMIT DROP")
      mapping.each_slice(5_000) do |slice|
        values = slice.map { |stale, keep| "(#{Integer(stale)}, #{keep.nil? ? 'NULL' : Integer(keep)})" }.join(",")
        connection.execute("INSERT INTO gene_retirements (stale_id, keep_id) VALUES #{values}")
      end

      # Two merged rows that were linked to each other would become one gene
      # regulating itself, which the gene_interactions_no_self_loops check
      # refuses; those edges go before anything moves.
      dropped = connection.exec_delete(<<~SQL, "GeneRowRetirement")
        DELETE FROM gene_interactions e
        USING gene_interactions x
        LEFT JOIN gene_retirements rs ON rs.stale_id = x.source_gene_id AND rs.keep_id IS NOT NULL
        LEFT JOIN gene_retirements rt ON rt.stale_id = x.target_gene_id AND rt.keep_id IS NOT NULL
        WHERE e.id = x.id
          AND (rs.stale_id IS NOT NULL OR rt.stale_id IS NOT NULL)
          AND COALESCE(rs.keep_id, x.source_gene_id) = COALESCE(rt.keep_id, x.target_gene_id)
      SQL

      { "source_gene_id" => "target_gene_id", "target_gene_id" => "source_gene_id" }.each do |column, other|
        dropped += connection.exec_delete(<<~SQL, "GeneRowRetirement")
          DELETE FROM gene_interactions gi
          USING (
            SELECT e.id, row_number() OVER (
                     PARTITION BY COALESCE(r.keep_id, e.#{column}), e.#{other}, e.source_db
                     ORDER BY (r.keep_id IS NOT NULL), e.id) AS rank
            FROM gene_interactions e
            LEFT JOIN gene_retirements r ON r.stale_id = e.#{column} AND r.keep_id IS NOT NULL
            WHERE e.#{column} IN (SELECT stale_id FROM gene_retirements WHERE keep_id IS NOT NULL
                                  UNION SELECT keep_id FROM gene_retirements WHERE keep_id IS NOT NULL)
          ) ranked
          WHERE gi.id = ranked.id AND ranked.rank > 1
        SQL
        connection.exec_update(<<~SQL, "GeneRowRetirement")
          UPDATE gene_interactions gi SET #{column} = r.keep_id
          FROM gene_retirements r WHERE gi.#{column} = r.stale_id AND r.keep_id IS NOT NULL
        SQL
      end

      repointed = connection.exec_update(<<~SQL, "GeneRowRetirement")
        UPDATE gene_metabolites gm SET gene_id = r.keep_id
        FROM gene_retirements r WHERE gm.gene_id = r.stale_id AND r.keep_id IS NOT NULL
      SQL
      # GeneMetabolite allows one link per gene and metabolite.
      connection.exec_delete(<<~SQL, "GeneRowRetirement")
        DELETE FROM gene_metabolites gm
        USING (
          SELECT id, row_number() OVER (PARTITION BY gene_id, metabolite_id ORDER BY id) AS rank
          FROM gene_metabolites
          WHERE gene_id IN (SELECT keep_id FROM gene_retirements WHERE keep_id IS NOT NULL)
        ) ranked
        WHERE gm.id = ranked.id AND ranked.rank > 1
      SQL
      connection.exec_update(<<~SQL, "GeneRowRetirement")
        UPDATE transcripts t SET gene_id = r.keep_id
        FROM gene_retirements r WHERE t.gene_id = r.stale_id
      SQL
      deleted = connection.exec_delete(
        "DELETE FROM genes g USING gene_retirements r WHERE g.id = r.stale_id", "GeneRowRetirement"
      )
      Result.new(deleted: deleted, repointed: repointed, interactions_dropped: dropped)
    end
  end
end
