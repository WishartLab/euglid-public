module RegulatoryData
  # Parses TFLink small-scale TSVs (one per organism) downloaded from
  # https://tflink.net/. Expected columns (simple format):
  #   UniprotID.TF, UniprotID.Target, Name.TF, Name.Target,
  #   GeneID.TF, GeneID.Target, Detection.method, PubmedID, Source.database
  # Missing optional columns are tolerated.
  class TflinkAdapter < BaseAdapter
    SOURCE_DB = "tflink".freeze

    REQUIRED_COLUMNS = %w[Name.TF Name.Target].freeze

    private

    def parse_file(path, &block)
      open_tsv(path) do |io|
        cols = parse_header(io)
        REQUIRED_COLUMNS.each do |req|
          raise "TFLink (#{path}): missing required column #{req}" unless cols.key?(req)
        end

        io.each_line do |line|
          row = line.chomp.split("\t", -1)
          next if skip_row?(row, cols)

          emit_record(row, cols, &block)
        end
      end
    end

    def skip_row?(_row, _cols)
      false
    end

    def emit_record(row, cols)
      source_symbol = normalize_symbol(row[cols["Name.TF"]])
      target_symbol = normalize_symbol(row[cols["Name.Target"]])
      return if source_symbol.nil? || target_symbol.nil?

      source_ncbi = (cols["NCBI.GeneID.TF"] || cols["GeneID.TF"])     ? normalize_ncbi_id(row[(cols["NCBI.GeneID.TF"] || cols["GeneID.TF"])])     : nil
      target_ncbi = (cols["NCBI.GeneID.Target"] || cols["GeneID.Target"]) ? normalize_ncbi_id(row[(cols["NCBI.GeneID.Target"] || cols["GeneID.Target"])]) : nil
      detection   = cols["Detection.method"] ? row[cols["Detection.method"]].to_s.strip : nil
      pmids       = cols["PubmedID"]         ? normalize_pmids(row[cols["PubmedID"]])   : []
      source_dbs  = cols["Source.database"]  ? row[cols["Source.database"]].to_s.strip  : nil

      record_id = [ source_symbol, target_symbol, pmids.sort.join(","), detection ].join("|")

      yield Record.new(
        source_symbol:    source_symbol,
        target_symbol:    target_symbol,
        source_ncbi_id:   source_ncbi,
        target_ncbi_id:   target_ncbi,
        source_locus:     nil,
        target_locus:     nil,
        interaction_type: "binds",
        confidence:       infer_confidence(pmids, source_dbs),
        evidence:         [ detection, source_dbs ].compact.reject(&:empty?).join(" / "),
        pubmed_ids:       pmids,
        source_db:        source_db,
        source_record_id: record_id
      )
    end

    # Detection methods describe an assay, not the direction of regulation.
    # The historical "binds" storage bucket means unspecified effect.

    # Curated-only confidence:
    #   high   = small-scale evidence with >=2 distinct PMIDs OR multi-source agreement
    #   medium = small-scale evidence with 1 PMID
    #   low    = no PMIDs (unusual for the SS file; will be filtered out by ingester)
    def infer_confidence(pmids, source_dbs)
      multi_source = source_dbs.to_s.split(/[;,]/).map(&:strip).reject(&:empty?).size >= 2
      return "high"   if pmids.size >= 2 || multi_source
      return "medium" if pmids.size == 1

      "low"
    end
  end
end
