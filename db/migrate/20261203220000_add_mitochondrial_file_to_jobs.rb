# A separate mitochondrial (chrM) VCF beside a single human VCF, as GATK's
# mitochondrial mode and TCAG's pipeline write it (`*.mt.vcf.gz`). The
# normalizer joins it to the main file before anything else, so the run reads as
# if the caller had written chrM into the main VCF.
#
# mitochondrial_file: {"path", "filename"} beside a single file, or nil. A
#                     three-file trio keeps each person's in their source_files
#                     entry ("mitochondrial") instead.
class AddMitochondrialFileToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :mitochondrial_file, :jsonb
  end
end
