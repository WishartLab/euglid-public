require "set"

module RegulatoryData
  # Signed TF → target pairs from Gene Ontology annotations (GAF 2.2, CC BY
  # 4.0): an annotation to a transcription-regulation term whose extension
  # names the regulated gene, as `has_input(FB:FBgn0262370)` (or the older
  # `has_regulation_target`). The term gives the sign: positive regulation of
  # transcription and activator / coactivator activity activate; the negative
  # terms and repressor / corepressor activity repress. NOT annotations and
  # electronic ones (IEA) are skipped.
  #
  # Genes are named by their model-organism database. NCBI's gene_info for
  # the species, kept beside the GAF as `<key>.gene_info.gz`, maps those IDs
  # to NCBI Gene IDs by their dbXrefs (GO's `FB:FBgn…` is NCBI's
  # `FLYBASE:FBgn…`: the part after the prefix matches). UniProtKB IDs (human
  # GOA, some mouse rows) resolve against the genes' UniProt accessions.
  class GoAdapter < BaseAdapter
    SOURCE_DB = "go".freeze
    TERMS = {
      "GO:0045944" => [ "activates", "positive regulation of transcription by RNA polymerase II" ],
      "GO:0045893" => [ "activates", "positive regulation of DNA-templated transcription" ],
      "GO:1903508" => [ "activates", "positive regulation of nucleic acid-templated transcription" ],
      "GO:0001228" => [ "activates", "DNA-binding transcription activator activity, RNA polymerase II-specific" ],
      "GO:0001216" => [ "activates", "DNA-binding transcription activator activity" ],
      "GO:0003713" => [ "activates", "transcription coactivator activity" ],
      "GO:0000122" => [ "represses", "negative regulation of transcription by RNA polymerase II" ],
      "GO:0045892" => [ "represses", "negative regulation of DNA-templated transcription" ],
      "GO:1903507" => [ "represses", "negative regulation of nucleic acid-templated transcription" ],
      "GO:0001227" => [ "represses", "DNA-binding transcription repressor activity, RNA polymerase II-specific" ],
      "GO:0001217" => [ "represses", "DNA-binding transcription repressor activity" ],
      "GO:0003714" => [ "represses", "transcription corepressor activity" ]
    }.freeze
    TARGET = /\b(?:has_input|has_regulation_target)\(([^)]+)\)/

    private

    def parse_file(path)
      info = path.to_s.sub(/\.gaf(?=(\.gz)?\z)/, ".gene_info")
      ids = info == path.to_s ? {} : gene_ids(info)
      pairs = {}
      open_tsv(path) do |io|
        io.each_line do |line|
          next if line.start_with?("!")

          collect(pairs, line.chomp.split("\t", -1), ids)
        end
      end
      pairs.each_value { |pair| (record = record_for(pair)) && yield(record) }
    end

    def collect(pairs, row, ids)
      return if row.size < 16 || row[3].to_s.include?("NOT") || row[6] == "IEA"

      sign, name = TERMS[row[4]]
      return unless sign

      regulator = gene(row[0], row[1], ids).merge(symbol: normalize_symbol(row[2]))
      row[15].to_s.scan(TARGET).flatten.uniq.each do |target_id|
        db, local = target_id.split(":", 2)
        target = gene(db, local, ids)
        next if target.values.compact.empty?

        key = [ regulator.values_at(:ncbi, :uniprot, :symbol), target.values_at(:ncbi, :uniprot) ]
        pair = pairs[key] ||= { regulator: regulator, target: target, signs: Set.new, pmids: Set.new,
                                terms: Set.new, codes: Set.new, by: Set.new }
        pair[:signs] << sign
        pair[:pmids].merge(row[5].to_s.split("|").filter_map { |ref| ref.delete_prefix("PMID:") if ref.start_with?("PMID:") })
        pair[:terms] << name
        pair[:codes] << row[6]
        pair[:by] << row[14] if row[14].present?
      end
    end

    # { ncbi:, uniprot: } for a GAF gene ID such as "FB" + "FBgn0000017".
    def gene(db, local, ids)
      return { ncbi: nil, uniprot: local.to_s.sub(/-\d+\z/, "") } if db == "UniProtKB"

      { ncbi: ids[local.to_s], uniprot: nil }
    end

    def record_for(pair)
      sign = pair[:signs].one? ? pair[:signs].first : "binds"
      pmids = pair[:pmids].to_a.sort
      target = pair[:target]
      Record.new(
        source_symbol: pair[:regulator][:symbol], target_symbol: nil,
        source_ncbi_id: pair[:regulator][:ncbi], target_ncbi_id: target[:ncbi],
        source_uniprot: pair[:regulator][:uniprot], target_uniprot: target[:uniprot],
        source_locus: nil, target_locus: nil,
        interaction_type: sign,
        confidence: pmids.size >= 2 ? "high" : (pmids.size == 1 ? "medium" : "low"),
        evidence: "GO: #{pair[:terms].to_a.sort.join('; ')} (#{pair[:codes].to_a.sort.join(', ')}; #{pair[:by].to_a.sort.join(', ')})",
        pubmed_ids: pmids, source_db: SOURCE_DB,
        source_record_id: [ pair[:regulator][:ncbi] || pair[:regulator][:uniprot] || pair[:regulator][:symbol],
                            target[:ncbi] || target[:uniprot] ].join("|")
      )
    end

    # Model-organism ID (the part after the database prefix) => NCBI Gene ID.
    def gene_ids(path)
      return {} unless File.exist?(path)

      ids = {}
      open_tsv(path) do |io|
        io.each_line do |line|
          next if line.start_with?("#")

          cols = line.chomp.split("\t", 7)
          cols[5].to_s.split("|").each do |xref|
            local = xref.split(":", 2)[1]
            ids[local] ||= Integer(cols[1]) if local
          end
        end
      end
      ids
    end
  end
end
