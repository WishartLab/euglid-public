module RegulatoryData
  # Maps each downloadable source TSV (by the organism "key" used in the
  # `regulatory:ingest_sources` rake task) to the set of NCBI taxonomy IDs it
  # legitimately applies to.
  #
  # `genome.organism_id` is an NCBI taxid (e.g. 9606 human, 559292 yeast
  # S288C), so the ingester only feeds a source file into a genome whose taxid
  # is listed here. This prevents cross-species false-positive edges that would
  # otherwise arise from homologous gene symbols shared across organisms
  # (e.g. human TP53 matching a same-named gene in another genome).
  #
  # Taxid sets intentionally list both the species-level taxid used by the
  # curated databases and the reference-strain taxid NCBI assemblies report.
  module SourceCatalog
    module_function

    ORGANISM_TAXIDS = {
      "human"       => [ 9606 ],
      "mouse"       => [ 10090 ],
      "rat"         => [ 10116 ],
      "fly"         => [ 7227 ],
      "worm"        => [ 6239 ],
      # TFLink publishes only a large-scale (ChIP-seq) file for zebrafish.
      "zebrafish"   => [ 7955 ],
      "arabidopsis" => [ 3702 ],
      # TFLink / YEASTRACT yeast data is S. cerevisiae (species 4932); NCBI's
      # reference assembly GCF_000146045.2 reports strain S288C (559292).
      "yeast"       => [ 4932, 559292 ],
      # Fission yeast: species 4896, as NCBI's reference assembly GCF_000002945.2
      # reports it; 284812 is strain 972h-, which UniProt files it under.
      "pombe"       => [ 4896, 284812 ],
      # Garden pea, filed by NCBI as Lathyrus oleraceus (formerly Pisum sativum).
      "pea"         => [ 3888 ]
    }.freeze

    # What NCBI's locus tags put before the organism database's own gene ID,
    # which GTRD and CIS-BP use: fission yeast "SPOM_SPAC3A11.12C" is PomBase's
    # SPAC3A11.12c.
    LOCUS_PREFIXES = { "pombe" => "SPOM_" }.freeze

    def locus_prefix_for(key)
      LOCUS_PREFIXES[key.to_s]
    end

    # Every source TSV lives at tmp/regulatory/<db>/<key>.tsv, where <key> is
    # the organism key above. YEASTRACT files have arbitrary export names but
    # are always S. cerevisiae.
    def organism_key_for(db, basename_without_ext)
      return "yeast" if db.to_s == "yeastract"

      basename_without_ext.to_s
    end

    def taxids_for_key(key)
      ORGANISM_TAXIDS[key] || []
    end

    def key_matches_taxid?(key, taxid)
      taxid.present? && taxids_for_key(key).include?(taxid.to_i)
    end

    # Organism keys whose source data applies to the given taxid.
    def keys_for_taxid(taxid)
      return [] if taxid.blank?

      ORGANISM_TAXIDS.select { |_key, taxids| taxids.include?(taxid.to_i) }.keys
    end

    def organism_keys
      ORGANISM_TAXIDS.keys
    end
  end
end
