# A trio can be submitted two ways, and they are not scientifically equivalent.
#
# One jointly-called multi-sample VCF means the caller examined every sample at
# every site, so a parent's 0/0 is real evidence of hom-ref. Three separately
# called VCFs mean absence is just absence — the parent might be hom-ref, or might
# be uncovered. The no-call guard depends entirely on that distinction: on the GIAB
# trio the same variants yield 10 confident de novo calls when the run is flagged
# joint_called=false, and roughly 1,896 when it is not.
#
# No file reliably reveals which case it is. `bcftools merge` writes ./. for missing
# genotypes, but other pipelines fill 0/0, which is indistinguishable from a real
# hom-ref call. So it has to be recorded at submission rather than inferred — until
# now the API had no way to carry it, and VariantTableIngester fell through to
# "more than one sample means jointly called", which is the unsafe guess.
#
# source_files holds the per-sample uploads when the submitter provides three files
# instead of one merged VCF: [{"path":…, "role":"proband", "filename":…}]. Keyed by
# role rather than by VCF sample name (which is what pedigree_roles holds), because
# at upload time the sample names inside those files are not yet known.
class AddTrioSubmissionToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :joint_called, :boolean, null: true
    add_column :jobs, :source_files, :jsonb, default: [], null: false
  end
end
