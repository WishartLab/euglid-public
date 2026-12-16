# The protein tier of FASTA reference matching compares an upload's six-frame
# translation with each reference's proteome sketch, kept beside genome.sig.
class AddProteomeSignaturePathToGenomes < ActiveRecord::Migration[8.0]
  def change
    add_column :genomes, :proteome_signature_path, :string,
               comment: "sourmash sketch of the reference's NCBI proteins (protein k=10), for matching distant uploads."
  end
end
