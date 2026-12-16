# A FASTA submission may name an NCBI assembly accession instead of uploading a
# file; its worker downloads the assembly first (GenomeAccessionFetch).
class AddGenomeAccessionToJobs < ActiveRecord::Migration[8.0]
  def change
    add_column :jobs, :genome_accession, :string,
               comment: "The NCBI assembly accession a FASTA submission named instead of uploading a file; null for an upload."
  end
end
