module RegulatoryData
  # Reads the inferred pea links that `rake regulatory:build_pea_atlas` writes to
  # tmp/regulatory/pea_atlas/pea.tsv (bioservice/scripts/build_pea_atlas_network.py).
  # Each row is a catalogue TF and a gene that are mutual top-10 co-expression
  # partners in the pea transcriptomic atlas, with both endpoints already mapped
  # from pea genome v1a to the browsed assembly's NCBI GeneIDs.
  #
  # Co-expression shows neither binding nor a sign, so every record is an
  # unspecified effect ("binds" bucket) on the separate "inferred" tier, and
  # carries no PubMed IDs: the atlas paper is cited by the source, not per link.
  class PeaAtlasAdapter < BaseAdapter
    SOURCE_DB = "pea_atlas".freeze

    REQUIRED_COLUMNS = %w[
      tf_gene_id target_gene_id tf_v1a target_v1a tf_family
      mutual_rank mutual_rank_centred pearson_r pearson_r_centred
    ].freeze

    private

    def parse_file(path, &block)
      open_tsv(path) do |io|
        cols = parse_header(io)
        missing = REQUIRED_COLUMNS - cols.keys
        raise "Pea atlas (#{path}): missing columns #{missing.join(', ')}" if missing.any?

        io.each_line do |line|
          row = line.chomp.split("\t", -1)
          next if row.all?(&:blank?)

          emit_record(row.each_with_index.to_h { |value, i| [ cols.key(i), value.strip ] }, path, &block)
        end
      end
    end

    def emit_record(row, path)
      source = normalize_ncbi_id(row["tf_gene_id"])
      target = normalize_ncbi_id(row["target_gene_id"])
      raise "Pea atlas (#{path}): row without NCBI GeneIDs: #{row.values.join(' ')}" unless source && target

      yield Record.new(
        source_symbol:    nil,
        target_symbol:    nil,
        source_ncbi_id:   source,
        target_ncbi_id:   target,
        source_locus:     nil,
        target_locus:     nil,
        interaction_type: "binds",
        confidence:       "inferred",
        evidence:         evidence(row),
        pubmed_ids:       [],
        source_db:        SOURCE_DB,
        source_record_id: "#{row['tf_v1a']}|#{row['target_v1a']}"
      )
    end

    def evidence(row)
      "Co-expressed in the pea transcriptomic atlas (81 conditions, 7 studies): mutual rank " \
        "#{row['mutual_rank']} (#{row['mutual_rank_centred']} with each study centred), Pearson r " \
        "#{row['pearson_r']} (#{row['pearson_r_centred']}). #{row['tf_family']} factor in the pea TF " \
        "catalogue. Pea genome v1a #{row['tf_v1a']} → #{row['target_v1a']}, mapped to this assembly by " \
        "reciprocal best protein match."
    end
  end
end
