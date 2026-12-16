# Tier 1 ClinVar enrichment: layer the richer, pre-flattened attributes from
# NCBI's `variant_summary.txt` (GRCh38 rows) on top of the VCF-sourced core
# columns. See lib/tasks/clinvar_summary.rake and app/services/clinvar_summary_mapper.rb.
class EnrichClinvarVariantsTier1 < ActiveRecord::Migration[8.0]
  def change
    change_table :clinvar_variants, bulk: true do |t|
      # Structured gene (vs the "SYMBOL:ID" string already in gene_info)
      t.string  :gene_symbol
      t.integer :gene_id
      t.string  :hgnc_id

      # ClinVar's split classification model (2024+)
      t.string  :germline_classification
      t.integer :clin_sig_simple
      t.string  :somatic_clinical_impact
      t.string  :oncogenicity_classification
      t.date    :last_evaluated
      t.integer :number_submitters

      # Identifiers / cross-references
      t.string  :rcv_accessions, array: true, default: []
      t.string  :clingen_allele_id
      t.string  :omim_ids, array: true, default: []
      t.string  :scv_ids, array: true, default: []

      # Conditions with ontology IDs, e.g.
      #   [{ "name" => "...", "xrefs" => [{ "db" => "MONDO", "id" => "MONDO:0013342" }, ...] }]
      t.jsonb   :conditions, default: []

      # Provenance: ReleaseDate of the source variant_summary.txt
      t.date    :source_release_date
    end

    add_index :clinvar_variants, :gene_symbol
    add_index :clinvar_variants, :germline_classification
    add_index :clinvar_variants, :clingen_allele_id
    add_index :clinvar_variants, :conditions, using: :gin
  end
end
