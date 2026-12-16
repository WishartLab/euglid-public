# The cascade a submitter asked for, if any.
#
# Cascade selection is otherwise decided by what the run contains, which is right
# for the copy-number half — a CNV cascade over a run with no CNVs is noise — but
# wrong for the sequence half, where "filter my variants by the published NeWGS
# methods" is a legitimate request the pipeline had no way to receive. `newgs_snv`
# and `giab_benchmark` were reachable only from a rake task.
#
# Nullable, and null means the default cascade. Validated against
# FilterTemplates.names at use, not by a DB constraint: the set of shipped
# templates is application knowledge that changes with a deploy, and a check
# constraint would need a migration every time one is added.
class AddFilterTemplateToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :filter_template, :string
  end
end
