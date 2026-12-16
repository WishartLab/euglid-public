module RegulatoryData
  # GTRD's target genes (gtrd.biouml.org, current release): for each
  # transcription factor, the genes whose promoter (-1000/+100 around the TSS)
  # holds at least one GTRD ChIP-seq meta-cluster of it. `regulatory:ingest_sources`
  # keeps one file per factor, named by its UniProt accession, with columns
  # ID (the gene's Ensembl ID: the AGI code for Arabidopsis), Gene symbol and
  # SiteCount. Binding near a gene does not show regulation, so every record
  # is the low tier, unsigned, like TFLink's large-scale set. The factor is
  # named through UniProt's ID mapping (`<dir>.idmapping.tab.gz` beside the
  # files), else by its UniProt accession; targets by locus tag (AGI code;
  # for fission yeast the PomBase ID, which NCBI's locus tags carry after a
  # prefix: SourceCatalog.locus_prefix_for). Terms: free for non-commercial
  # use with citation.
  class GtrdAdapter < BaseAdapter
    SOURCE_DB = "gtrd".freeze

    def initialize(tsv_paths:, idmapping_path: nil, locus_prefix: nil)
      super(tsv_paths: tsv_paths)
      @idmapping_path = idmapping_path
      @locus_prefix = locus_prefix.to_s
    end

    def keeps_low_confidence?
      true
    end

    private

    def parse_file(path)
      accession = File.basename(path).sub(/\.(txt|tsv)\z/, "")
      regulator = gene_ids[accession]
      open_tsv(path) do |io|
        cols = parse_header(io)
        raise "GTRD (#{path}): missing ID column" unless cols.key?("ID")

        io.each_line do |line|
          row = line.chomp.split("\t", -1)
          target = normalize_symbol(row[cols["ID"]])
          next unless target

          sites = row[cols["SiteCount"]].to_i if cols["SiteCount"]
          yield Record.new(
            # The target by its locus tag only: GTRD's symbol may name another gene.
            source_symbol: nil, target_symbol: nil,
            source_ncbi_id: regulator, target_ncbi_id: nil, source_uniprot: (accession unless regulator),
            source_locus: nil, target_locus: "#{@locus_prefix}#{target}",
            interaction_type: "binds", confidence: "low",
            evidence: sites ? "GTRD ChIP-seq meta-clusters in the promoter (-1000/+100): #{sites}" : "GTRD ChIP-seq meta-cluster in the promoter (-1000/+100)",
            pubmed_ids: [], source_db: SOURCE_DB, source_record_id: "#{accession}|#{target}"
          )
        end
      end
    end

    # UniProt accession => NCBI Gene ID, where UniProt's mapping gives one.
    def gene_ids
      @gene_ids ||= begin
        ids = {}
        if @idmapping_path && File.exist?(@idmapping_path)
          open_tsv(@idmapping_path) do |io|
            io.each_line do |line|
              accession, _name, genes = line.split("\t", 4)
              list = genes.to_s.split(";").map(&:strip).reject(&:empty?)
              ids[accession] = Integer(list.first) if list.size == 1 && list.first.match?(/\A\d+\z/)
            end
          end
        end
        ids
      end
    end
  end
end
