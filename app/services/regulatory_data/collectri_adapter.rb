require "json"
require "set"

module RegulatoryData
  # CollecTRI (Müller-Dott et al. 2023) as OmniPath serves it: one TSV per
  # organism from `regulatory:ingest_sources`. CollecTRI pools TF → target
  # pairs from 12 resources and decides each pair's sign by a vote of the
  # literature (`CollecTRI_sign_decision` "PMID"); pairs it could not sign
  # that way are set to activation by "regulon" or "default activation".
  # Only literature-decided signs are kept; the rest are unspecified.
  #
  # Human rows are CollecTRI's own (source `collectri`, tier by the number of
  # CollecTRI publications). OmniPath's mouse and rat files are the human
  # network carried across by orthology: those rows are `collectri_ortholog`,
  # the inferred tier, and only the literature-signed ones are imported.
  # A regulator that is a complex (AP-1, NF-κB) is credited to each member.
  #
  # Genes are matched by NCBI Gene ID where UniProt's ID mapping for the
  # species (`<key>.idmapping.tab.gz` beside the TSV, from
  # `regulatory:ingest_sources`) gives exactly one for the row's UniProt
  # accession, else by symbol. OmniPath's orthology files often have no symbol
  # and repeat the accession in its place (most rat rows), so without the
  # mapping those pairs cannot be placed.
  class CollectriAdapter < BaseAdapter
    SOURCE_DB = "collectri".freeze
    ORTHOLOG_DB = "collectri_ortholog".freeze
    HUMAN = "9606".freeze
    REQUIRED = %w[source target source_genesymbol target_genesymbol is_stimulation is_inhibition references extra_attrs].freeze

    def keeps_low_confidence?
      false
    end

    private

    # One record per regulator → target pair. A pair can come twice, through
    # a complex (AP-1) and through the member alone; its literature sign
    # survives an unsigned duplicate, and opposite signs leave it unsigned.
    def parse_file(path, &block)
      pairs = {}
      @gene_ids = uniprot_gene_ids(path.to_s.sub(/\.tsv(\.gz)?\z/, ".idmapping.tab.gz"))
      open_tsv(path) do |io|
        cols = parse_header(io)
        missing = REQUIRED - cols.keys
        raise "CollecTRI (#{path}): missing columns #{missing.join(', ')}" if missing.any?

        io.each_line { |line| collect(pairs, line.chomp.split("\t", -1), cols) }
      end
      pairs.each { |key, pair| (record = record_for(key, pair)) && yield(record) }
    end

    def collect(pairs, row, cols)
      return if row[cols["target"]].to_s.start_with?("COMPLEX:")

      target = endpoint(row[cols["target"]], row[cols["target_genesymbol"]])
      symbols = row[cols["source_genesymbol"]].to_s.split("_")
      accessions = row[cols["source"]].to_s.delete_prefix("COMPLEX:").split("_")
      accessions = [] unless accessions.size == symbols.size
      regulators = symbols.each_with_index.filter_map { |sym, i| endpoint(accessions[i], sym) }
      return if target.nil? || regulators.empty?

      native = cols["ncbi_tax_id_source"].nil? || row[cols["ncbi_tax_id_source"]].to_s == HUMAN
      decision = Array(sign_decision(row[cols["extra_attrs"]]))
      sign = decision.include?("PMID") ? sign_of(row, cols) : nil
      complex = regulators.size > 1 ? regulators.map { |g| g[:label] }.join("–") : nil
      regulators.each do |regulator|
        pair = pairs[[ regulator[:label], target[:label] ]] ||= { regulator: regulator, target: target, native: native,
                                                                signs: Set.new, literature: false, decisions: Set.new,
                                                                pmids: Set.new, complexes: Set.new }
        pair[:signs] << sign if sign
        pair[:literature] ||= decision.include?("PMID")
        pair[:decisions].merge(decision)
        pair[:pmids].merge(collectri_pmids(row[cols["references"]]))
        pair[:complexes] << complex if complex
      end
    end

    def record_for(key, pair)
      sign = pair[:signs].one? ? pair[:signs].first : nil
      return nil if !pair[:native] && sign.nil?

      pmids = pair[:pmids].to_a
      evidence = [
        pair[:native] ? "CollecTRI" : "CollecTRI human network, carried across by orthology (OmniPath)",
        if sign then "sign from the literature"
        elsif pair[:literature] then "sign unclear: its sources disagree"
        else "sign not established (#{pair[:decisions].to_a.join(', ').presence || 'no decision'})"
        end,
        ("as part of the #{pair[:complexes].to_a.join(', ')} complex" if pair[:complexes].any?)
      ].compact.join("; ")

      regulator, target = pair.values_at(:regulator, :target)
      Record.new(
        source_symbol: regulator[:symbol], target_symbol: target[:symbol],
        source_ncbi_id: regulator[:ncbi], target_ncbi_id: target[:ncbi],
        source_uniprot: regulator[:uniprot], target_uniprot: target[:uniprot],
        source_locus: nil, target_locus: nil,
        interaction_type: sign || "binds",
        confidence: pair[:native] ? tier(pmids) : "inferred",
        evidence: evidence, pubmed_ids: pmids,
        source_db: pair[:native] ? SOURCE_DB : ORTHOLOG_DB,
        source_record_id: key.join("|")
      )
    end

    # A gene as { label:, symbol:, uniprot:, ncbi: }. The symbol is dropped
    # when OmniPath repeats the UniProt accession in its place.
    def endpoint(accession, symbol)
      accession = accession.to_s.strip.presence
      symbol = normalize_symbol(symbol)
      symbol = nil if symbol && accession && symbol.casecmp?(accession)
      ncbi = accession && @gene_ids[accession]
      return nil unless symbol || accession

      { label: symbol || accession, symbol: symbol, uniprot: accession, ncbi: ncbi }
    end

    # UniProtKB accession => NCBI Gene ID, from UniProt's idmapping_selected
    # (column 1 the accession, column 3 its Gene IDs, "; "-separated). An
    # accession with several Gene IDs is left to the symbol.
    def uniprot_gene_ids(path)
      return {} unless File.exist?(path)

      ids = {}
      open_tsv(path) do |io|
        io.each_line do |line|
          accession, _name, gene_ids = line.split("\t", 4)
          genes = gene_ids.to_s.split(";").map(&:strip).reject(&:empty?)
          ids[accession] = Integer(genes.first) if genes.size == 1 && genes.first.match?(/\A\d+\z/)
        end
      end
      ids
    end

    def sign_decision(extra)
      JSON.parse(extra.presence || "{}")["CollecTRI_sign_decision"]
    rescue JSON::ParserError
      nil
    end

    # OmniPath merges every resource's view of the pair; with a literature
    # decision, the pair is one-signed unless resources disagree.
    def sign_of(row, cols)
      up = row[cols["is_stimulation"]] == "True"
      down = row[cols["is_inhibition"]] == "True"
      return "activates" if up && !down
      return "represses" if down && !up

      nil
    end

    # Only CollecTRI's own citations ("CollecTRI:123", "CollecTRI2:123"); the
    # record also lists TRRUST's and DoRothEA's, which those sources carry.
    def collectri_pmids(references)
      references.to_s.split(";").filter_map do |ref|
        prefix, id = ref.split(":", 2)
        id if prefix.to_s.start_with?("CollecTRI") && id.to_s.match?(/\A\d+\z/)
      end.uniq
    end

    def tier(pmids)
      return "high" if pmids.size >= 2
      return "medium" if pmids.size == 1

      "low"
    end
  end
end
