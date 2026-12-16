# Two cascades over one run.
#
# Until now a run had exactly one cascade — VariantIngestJob hardcoded
# RareDiseaseCascade — so a pass could be identified by its ordinal alone. An
# SV/CNV submission needs the CNV cascade *and* an SNV cascade over the same run,
# and "pass 1" then means two different things.
#
# The alternative was one run per cascade, which breaks the rule that one
# submission is one run and makes every API consumer reassemble a submission from
# two ids. A key on the pass is the smaller lie to nobody.
#
# The default backfills correctly by construction: every pass that exists today
# came from the hardcoded RareDiseaseCascade.
class AddTemplateToAnalysisPasses < ActiveRecord::Migration[8.0]
  def up
    # Literal rather than FilterTemplates::DEFAULT: a migration has to keep
    # meaning what it meant if that constant is ever renamed.
    add_column :analysis_passes, :template, :string, null: false, default: "rare_disease"
    add_column :run_variants, :first_pass_template, :string

    remove_index :analysis_passes, name: "index_analysis_passes_on_analysis_run_id_and_ordinal"
    add_index :analysis_passes, %i[analysis_run_id template ordinal],
              unique: true, name: "index_analysis_passes_on_run_template_ordinal"

    # A variant already surfaced was surfaced by that same cascade. Leaving these
    # null would make PassRunner#reset! unable to tell which cascade claimed them.
    execute <<~SQL.squish
      UPDATE run_variants SET first_pass_template = 'rare_disease'
      WHERE first_pass_ordinal IS NOT NULL
    SQL
  end

  def down
    remove_index :analysis_passes, name: "index_analysis_passes_on_run_template_ordinal"
    add_index :analysis_passes, %i[analysis_run_id ordinal],
              unique: true, name: "index_analysis_passes_on_analysis_run_id_and_ordinal"
    remove_column :run_variants, :first_pass_template
    remove_column :analysis_passes, :template
  end
end
