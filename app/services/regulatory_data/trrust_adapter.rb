module RegulatoryData
  # Parses TRRUST v2 TSV (no header, 4 columns):
  #   TF \t Target \t Mode \t PMIDs (semicolon-separated)
  # Files: trrust_rawdata.human.tsv, trrust_rawdata.mouse.tsv
  # From https://www.grnpedia.org/trrust/downloadnetwork.php
  class TrrustAdapter < BaseAdapter
    SOURCE_DB = "trrust".freeze

    MODE_MAP = {
      "Activation" => "activates",
      "Repression" => "represses",
      "Unknown"    => "binds"
    }.freeze

    private

    def parse_file(path)
      open_tsv(path) do |io|
        io.each_line do |line|
          row = line.chomp.split("\t", -1)
          next if row.size < 4

          source_symbol = normalize_symbol(row[0])
          target_symbol = normalize_symbol(row[1])
          mode          = row[2].to_s.strip
          pmids         = normalize_pmids(row[3])

          next if source_symbol.nil? || target_symbol.nil?

          interaction_type = MODE_MAP[mode] || "binds"
          confidence       = pmids.size >= 2 ? "high" : "medium"
          record_id        = [ source_symbol, target_symbol, mode, pmids.sort.join(",") ].join("|")

          yield Record.new(
            source_symbol:    source_symbol,
            target_symbol:    target_symbol,
            source_ncbi_id:   nil,
            target_ncbi_id:   nil,
            source_locus:     nil,
            target_locus:     nil,
            interaction_type: interaction_type,
            confidence:       confidence,
            evidence:         "TRRUST mode=#{mode}",
            pubmed_ids:       pmids,
            source_db:        SOURCE_DB,
            source_record_id: record_id
          )
        end
      end
    end
  end
end
