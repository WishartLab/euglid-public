# E5: UniProt's positional annotation of a protein, so ACMG PM1 can ask whether a
# variant lands in a functional part of it.
#
# Its own table rather than `reference_evidence_records`, because every other
# reference source is keyed by gene or disease and answers a set-membership
# question. This one is keyed by an interval in *protein* coordinates and answers
# a range query — "which features contain residue 883" — which is an index shape
# the shared table cannot provide.
class CreateProteinFeatures < ActiveRecord::Migration[8.0]
  def change
    create_table :protein_features do |t|
      t.string  :gene_symbol, null: false
      t.string  :uniprot_accession, null: false
      # DOMAIN, TRANSMEM, ACT_SITE, BINDING, MOTIF. See ProteinFeature for why
      # TRANSMEM is in the set and REGION is not.
      t.string  :feature_type, null: false
      t.string  :name
      t.integer :start_pos, null: false
      t.integer :end_pos, null: false
      # The canonical isoform's length. Carried so a feature's *share* of the
      # protein is computable: a "domain" covering most of a protein is not the
      # "critical and well-established functional domain" PM1 means.
      t.integer :protein_length
      t.timestamps
    end

    add_index :protein_features, %i[gene_symbol start_pos end_pos],
              name: "index_protein_features_on_gene_and_span"
    add_index :protein_features,
              %i[uniprot_accession feature_type start_pos end_pos],
              unique: true, name: "index_protein_features_unique_span"
  end
end
