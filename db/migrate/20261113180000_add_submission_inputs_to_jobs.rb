# What a variant submission says beyond its main file: the family's sex and
# affected status, the copy-number and structural-variant files that join the
# run, and the build the files were called on when it is not GRCh38.
#
# pedigree:         {sample name => {"sex", "affected", "family_id", "pedigree_role"}}
#                   for a single file, from the form's table or a PED file. A
#                   three-file trio keeps each person's in source_files instead.
# structural_files: [{"path", "filename"}] beside a single file.
# source_build:     "GRCh37" when the submitter asked for the liftover; nil is GRCh38.
class AddSubmissionInputsToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :pedigree, :jsonb, default: {}, null: false
    add_column :jobs, :structural_files, :jsonb, default: [], null: false
    add_column :jobs, :source_build, :string
  end
end
