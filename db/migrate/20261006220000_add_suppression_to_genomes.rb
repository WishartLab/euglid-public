# Retiring a genome without deleting it (rake genomes:sync_reference_list).
#
# A retired genome keeps its row, chromosomes and genes; its status becomes
# `suppressed` and its folder moves out of the genomes tree, so it can be
# brought back with genomes:restore_suppressed. `superseded_by` names the
# assembly that replaces it: a complete genome stays live until that
# replacement is built, and is retired the moment it is.
class AddSuppressionToGenomes < ActiveRecord::Migration[8.0]
  def change
    add_column :genomes, :superseded_by, :string,
               comment: "Accession of the assembly that replaces this one; a complete genome is retired once that one is complete."
    add_column :genomes, :suppressed_at, :datetime,
               comment: "When the genome was retired (status suppressed) and its folder moved out of the genomes tree."
    add_index :genomes, :superseded_by
  end
end
