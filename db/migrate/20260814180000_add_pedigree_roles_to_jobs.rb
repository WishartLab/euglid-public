# A submitter can declare which VCF sample is the proband, mother, or father.
#
# Without this, roles could only come from StudyDesignResolver's TCAG-style
# `_C_`/`_M_`/`_F_` id hints, so any file not named that way (GIAB HG005/6/7, for
# instance) ingested as a `cohort` with no roles — which means no inheritance, no
# de novo, and every cascade pass that carries a `sample: "proband"` predicate
# reporting NOT EVALUATED. No web submission could produce a trio at all.
#
# Shape is {"<vcf sample name>" => "<pedigree role>"}, matching the `sample_roles:`
# keyword VariantTableIngester already accepts from `rake variants:merge_trio`.
class AddPedigreeRolesToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :pedigree_roles, :jsonb, default: {}, null: false
  end
end
