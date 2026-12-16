# Per-protein composition ratios, computed against the persisted
# `genes.protein_sequence` column. Mirrors the formulas in
# bioservice/services/ProteinCalculations.py (getCysMet / getTryptophanTyrosine)
# but never reads the sequence into application memory.
module GeneProteinRatios
  SQL = <<~SQL.squish.freeze
    UPDATE genes SET
      cysteine_content   = ROUND(100.0 * LENGTH(REGEXP_REPLACE(UPPER(protein_sequence), '[^C]', '', 'g'))::numeric
                                 / NULLIF(LENGTH(protein_sequence), 0), 2)::text || '%',
      methionine_content = ROUND(100.0 * LENGTH(REGEXP_REPLACE(UPPER(protein_sequence), '[^M]', '', 'g'))::numeric
                                 / NULLIF(LENGTH(protein_sequence), 0), 2)::text || '%',
      cys_met_ratio      = ROUND(100.0 * LENGTH(REGEXP_REPLACE(UPPER(protein_sequence), '[^CM]', '', 'g'))::numeric
                                 / NULLIF(LENGTH(protein_sequence), 0), 2)::text || '%',
      tryptophan_content = ROUND(100.0 * LENGTH(REGEXP_REPLACE(UPPER(protein_sequence), '[^W]', '', 'g'))::numeric
                                 / NULLIF(LENGTH(protein_sequence), 0), 2)::text || '%',
      tyrosine_content   = ROUND(100.0 * LENGTH(REGEXP_REPLACE(UPPER(protein_sequence), '[^Y]', '', 'g'))::numeric
                                 / NULLIF(LENGTH(protein_sequence), 0), 2)::text || '%',
      tryp_tyr_ratio     = ROUND(100.0 * LENGTH(REGEXP_REPLACE(UPPER(protein_sequence), '[^WY]', '', 'g'))::numeric
                                 / NULLIF(LENGTH(protein_sequence), 0), 2)::text || '%',
      updated_at         = NOW()
    WHERE genome_id = $1
      AND protein_sequence IS NOT NULL
      AND LENGTH(protein_sequence) > 0
  SQL

  def self.recompute!(genome_id)
    ActiveRecord::Base.connection.exec_update(SQL, "ProteinRatioUpdate", [ genome_id ])
  end
end
