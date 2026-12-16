# E4: ClinVar's missense variants, keyed by the residue they change.
#
# The finding assumed this was "a join over data already in Postgres". It is not.
# The loaded ClinVar release carries no protein HGVS at all — `hgvs LIKE '%p.%'`
# over all 4,434,309 rows returns nothing — so the index has to come from
# `variant_summary.txt.gz`, whose `Name` column is
# `NM_006245.4(PPP2R5D):c.592G>A (p.Glu198Lys)`.
#
# Its own table rather than columns on `clinvar_variants`, because the grain is
# different: one genomic variant is one row there, and here the question is
# "everything ClinVar knows about residue 198 of PPP2R5D", which is a range of
# rows across many variants and needs its own index.
class CreateClinvarProteinChanges < ActiveRecord::Migration[8.0]
  def change
    create_table :clinvar_protein_changes do |t|
      t.string  :gene_symbol, null: false
      t.string  :transcript
      t.integer :protein_position, null: false
      t.string  :ref_aa, null: false
      t.string  :alt_aa, null: false
      # Normalized to a five-term vocabulary; ClinVar's own string is kept beside
      # it because a reviewer reading "Pathogenic/Likely pathogenic" should see
      # what ClinVar actually said, not this pipeline's rounding of it.
      t.string  :classification, null: false
      t.string  :clinvar_significance
      t.integer :review_stars
      t.integer :variation_id, null: false
      t.timestamps
    end

    # The lookup every rule makes: what else is known at this residue.
    add_index :clinvar_protein_changes, %i[gene_symbol protein_position],
              name: "index_clinvar_protein_changes_on_residue"
    add_index :clinvar_protein_changes, %i[variation_id protein_position ref_aa alt_aa],
              unique: true, name: "index_clinvar_protein_changes_unique"
  end
end
