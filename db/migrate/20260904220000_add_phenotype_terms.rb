# F9/E3: the proband's own phenotype.
#
# HPO terms have been attached per *gene* since the reference knowledge landed —
# what a gene is known to cause. Nothing has ever accepted what the patient
# actually has, which is the other half of every phenotype-driven judgement:
# ACMG PP4, ClinGen CNV sections 5A and 5B, a per-patient panel, any ranking that
# is not purely by frequency.
#
# Two columns for one fact because the fact arrives before the run exists. A
# submitter types terms into the upload form, which creates a Job; the
# AnalysisRun is created minutes later by the ingest. Same shape as
# `jobs.filter_template` (F4).
#
# An array, not a join table: these are 3-15 opaque identifiers read as a set,
# always all at once, and never queried in the other direction.
class AddPhenotypeTerms < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :phenotype_terms, :string, array: true, null: false, default: []
    add_column :analysis_runs, :phenotype_terms, :string, array: true, null: false, default: []
  end
end
