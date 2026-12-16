module RegulatoryData
  # Parses YEASTRACT+ regulations. Two layouts:
  #
  # * The flat file YEASTRACT+ publishes (Yeastract-Regulations-
  #   Saccharomyces_cerevisiae_S288c-<date>.tsv.gz): one row per association
  #   and condition, with TFgene, TForf, TGgene, TGorf, Pubmedid, EvidenceCode
  #   (Direct = binding, Indirect = expression change after deleting or
  #   overexpressing the factor), EvidenceExperiment and AssociationType.
  #   Only pairs with direct (binding) evidence are imported, one record per
  #   pair, with every publication behind the pair. The effect is the sign
  #   the pair's signed rows agree on, or the one at least 80% of three or
  #   more of them give (GCN4 → HIS4: 36 activating rows, 1 repressing); else
  #   unspecified. A pair also shown to change the
  #   target's expression is high with two or more publications, else medium;
  #   a pair with binding only is the low tier, like TFLink's large-scale set.
  # * The older RegulationTwoColumnTable_Documented_*.tsv export:
  #   TF Systematic_Name, TF Standard_Name, Target Systematic_Name,
  #   Target Standard_Name, Regulation_Type, PMID(s).
  #
  # Yeast gene matching uses systematic names (locus_tag).
  class YeastractAdapter < BaseAdapter
    SOURCE_DB = "yeastract".freeze

    MODE_MAP = {
      "positive"   => "activates",
      "activation" => "activates",
      "negative"   => "represses",
      "repression" => "represses",
      "dual"       => "binds",
      "unknown"    => "binds"
    }.freeze

    FLAT_COLUMNS = %w[TFgene TForf TGgene TGorf Pubmedid EvidenceCode EvidenceExperiment AssociationType].freeze
    SIGNS = { "positive" => "activates", "negative" => "represses" }.freeze
    MAJORITY = 0.8
    MAJORITY_ROWS = 3

    def keeps_low_confidence?
      true
    end

    private

    def parse_file(path, &block)
      header = open_tsv(path) { |io| io.gets.to_s.chomp.split("\t").map(&:strip) }
      return parse_flat(path, header.each_with_index.to_h, &block) if (FLAT_COLUMNS - header).empty?

      parse_matrix(path, &block)
    end

    # Two passes over the flat file, so only the binding pairs are held.
    def parse_flat(path, cols)
      direct = Set.new
      each_flat_row(path) { |row| direct << pair_of(row, cols) if row[cols["EvidenceCode"]] == "Direct" }

      pairs = {}
      each_flat_row(path) do |row|
        key = pair_of(row, cols)
        next unless direct.include?(key)

        pair = pairs[key] ||= { tf: row[cols["TFgene"]], target: row[cols["TGgene"]], pmids: Set.new,
                                signs: Hash.new(0), binding: Set.new, expression: Set.new }
        pair[:pmids].merge(normalize_pmids(row[cols["Pubmedid"]]))
        sign = SIGNS[row[cols["AssociationType"]].to_s.strip.downcase]
        pair[:signs][sign] += 1 if sign
        experiment = row[cols["EvidenceExperiment"]].to_s.strip
        evidence = row[cols["EvidenceCode"]] == "Direct" ? :binding : :expression
        pair[evidence] << experiment unless experiment.empty? || row[cols["EvidenceCode"]] == "N/A"
      end

      pairs.each { |key, pair| yield flat_record(key, pair) }
    end

    def each_flat_row(path)
      open_tsv(path) do |io|
        io.gets
        io.each_line { |line| yield line.chomp.split("\t", -1) }
      end
    end

    def pair_of(row, cols)
      [ row[cols["TForf"]].to_s.strip, row[cols["TGorf"]].to_s.strip ]
    end

    def flat_record(key, pair)
      source_locus, target_locus = key
      pmids = pair[:pmids].to_a.sort
      confidence = if pair[:expression].empty? then "low"
      elsif pmids.size >= 2 then "high"
      else "medium"
      end
      evidence = [ ("Binding: #{pair[:binding].sort.join(', ')}" if pair[:binding].any?),
                   ("Expression: #{pair[:expression].sort.join(', ')}" if pair[:expression].any?) ].compact

      Record.new(
        source_symbol:    normalize_symbol(pair[:tf]) || source_locus,
        target_symbol:    normalize_symbol(pair[:target]) || target_locus,
        source_ncbi_id:   nil,
        target_ncbi_id:   nil,
        source_locus:     source_locus,
        target_locus:     target_locus,
        interaction_type: majority_sign(pair[:signs]),
        confidence:       confidence,
        evidence:         "YEASTRACT+ #{evidence.join('; ')}",
        pubmed_ids:       pmids,
        source_db:        SOURCE_DB,
        source_record_id: key.join("|")
      )
    end

    def majority_sign(signs)
      return signs.keys.first if signs.size == 1

      total = signs.values.sum
      sign, count = signs.max_by { |_, n| n }
      total >= MAJORITY_ROWS && count >= MAJORITY * total ? sign : "binds"
    end

    def parse_matrix(path)
      open_tsv(path) do |io|
        first_line = io.gets&.chomp.to_s
        looks_like_header = first_line.downcase.include?("tf")
        process_row(first_line.split("\t", -1)) { |r| yield r } unless looks_like_header

        io.each_line do |line|
          row = line.chomp.split("\t", -1)
          process_row(row) { |r| yield r }
        end
      end
    end

    def process_row(row)
      return if row.size < 4

      source_locus  = normalize_symbol(row[0])
      source_symbol = normalize_symbol(row[1]) || source_locus
      target_locus  = normalize_symbol(row[2])
      target_symbol = normalize_symbol(row[3]) || target_locus
      regulation    = row[4].to_s.strip.downcase
      pmids         = normalize_pmids(row[5])

      return if source_locus.nil? || target_locus.nil?

      interaction_type = MODE_MAP[regulation] || "binds"
      confidence       = pmids.size >= 2 ? "high" : "medium"

      record_id = [ source_locus, target_locus, regulation, pmids.sort.join(",") ].join("|")

      yield Record.new(
        source_symbol:    source_symbol,
        target_symbol:    target_symbol,
        source_ncbi_id:   nil,
        target_ncbi_id:   nil,
        source_locus:     source_locus,
        target_locus:     target_locus,
        interaction_type: interaction_type,
        confidence:       confidence,
        evidence:         regulation.empty? ? "YEASTRACT documented" : "YEASTRACT #{regulation}",
        pubmed_ids:       pmids,
        source_db:        SOURCE_DB,
        source_record_id: record_id
      )
    end
  end
end
