# One `genes` row per locus: (genome_id, chromosome_accession, gene_id).
#
# Production held 1,065 extra rows over 592 loci in 21 genomes on 2026-09-29,
# left by concurrent builds that each took a different first transcript from
# NCBI's product report. The unique index that follows cannot be built over
# them, so each locus keeps its lowest id and the rest are removed.
#
# gene_interactions and gene_metabolites cascade on delete, so what points at a
# removed row is moved to the kept one first. An interaction edge the kept row
# already has (same target and source database) is the same edge twice and is
# dropped rather than moved, which is what the edge's unique index requires; so
# is a metabolite link the kept row already has, and an edge that would join
# the kept row to itself.
class DedupeGenesByLocus < ActiveRecord::Migration[8.0]
  def up
    # Candidates come through the (genome_id, gene_id) index, not a scan of the
    # 35 GB heap: a duplicated locus is always a duplicated GeneID.
    execute <<~SQL
      CREATE TEMP TABLE gene_duplicates ON COMMIT DROP AS
      WITH candidates AS (
        SELECT genome_id, gene_id FROM genes
        WHERE gene_id IS NOT NULL
        GROUP BY genome_id, gene_id HAVING count(*) > 1
      ), ranked AS (
        SELECT g.id, min(g.id) OVER (PARTITION BY g.genome_id, g.chromosome_accession, g.gene_id) AS keep_id
        FROM genes g JOIN candidates c USING (genome_id, gene_id)
        WHERE g.chromosome_accession IS NOT NULL
      )
      SELECT id AS stale_id, keep_id FROM ranked WHERE id <> keep_id
    SQL

    # An edge between two copies of one locus would become a self-loop, which
    # the gene_interactions_no_self_loops check refuses; drop those first.
    execute <<~SQL
      DELETE FROM gene_interactions e
      USING gene_interactions x
      LEFT JOIN gene_duplicates ds ON ds.stale_id = x.source_gene_id
      LEFT JOIN gene_duplicates dt ON dt.stale_id = x.target_gene_id
      WHERE e.id = x.id
        AND (ds.stale_id IS NOT NULL OR dt.stale_id IS NOT NULL)
        AND COALESCE(ds.keep_id, x.source_gene_id) = COALESCE(dt.keep_id, x.target_gene_id)
    SQL

    { "source_gene_id" => "target_gene_id", "target_gene_id" => "source_gene_id" }.each do |column, other|
      # Every edge that will point at the same kept row, other end and source
      # database is one edge: keep the kept row's own, else the oldest.
      execute <<~SQL
        DELETE FROM gene_interactions gi
        USING (
          SELECT e.id, row_number() OVER (
                   PARTITION BY COALESCE(d.keep_id, e.#{column}), e.#{other}, e.source_db
                   ORDER BY (d.keep_id IS NOT NULL), e.id) AS rank
          FROM gene_interactions e
          LEFT JOIN gene_duplicates d ON d.stale_id = e.#{column}
          WHERE e.#{column} IN (SELECT stale_id FROM gene_duplicates UNION SELECT keep_id FROM gene_duplicates)
        ) ranked
        WHERE gi.id = ranked.id AND ranked.rank > 1
      SQL
      execute <<~SQL
        UPDATE gene_interactions gi SET #{column} = d.keep_id
        FROM gene_duplicates d WHERE gi.#{column} = d.stale_id
      SQL
    end

    execute <<~SQL
      UPDATE gene_metabolites gm SET gene_id = d.keep_id
      FROM gene_duplicates d WHERE gm.gene_id = d.stale_id
    SQL
    execute <<~SQL
      DELETE FROM gene_metabolites gm
      USING (
        SELECT id, row_number() OVER (PARTITION BY gene_id, metabolite_id ORDER BY id) AS rank
        FROM gene_metabolites WHERE gene_id IN (SELECT keep_id FROM gene_duplicates)
      ) ranked
      WHERE gm.id = ranked.id AND ranked.rank > 1
    SQL
    execute <<~SQL
      UPDATE transcripts t SET gene_id = d.keep_id
      FROM gene_duplicates d WHERE t.gene_id = d.stale_id
    SQL
    execute "DELETE FROM genes g USING gene_duplicates d WHERE g.id = d.stale_id"
  end

  def down
    # The removed rows were copies; there is nothing to restore.
  end
end
