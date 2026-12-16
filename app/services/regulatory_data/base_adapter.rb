require "zlib"

module RegulatoryData
  class BaseAdapter
    Record = Struct.new(
      :source_symbol,
      :target_symbol,
      :source_ncbi_id,
      :target_ncbi_id,
      :source_locus,
      :target_locus,
      :interaction_type,
      :confidence,
      :evidence,
      :pubmed_ids,
      :source_db,
      :source_record_id,
      # UniProtKB accessions, for sources that name genes by their protein
      # (GO's human annotations); optional.
      :source_uniprot,
      :target_uniprot,
      keyword_init: true
    )

    def initialize(tsv_paths:)
      @tsv_paths = Array(tsv_paths).compact
    end

    def source_db
      self.class::SOURCE_DB
    end

    # The ingester drops low-tier records from curated sources (no publication
    # behind them). A source whose every record is low tier by design keeps them.
    def keeps_low_confidence?
      false
    end

    def each_record(&block)
      return enum_for(:each_record) unless block_given?

      @tsv_paths.each do |path|
        next unless File.exist?(path)

        parse_file(path, &block)
      end
    end

    private

    def parse_file(_path, &_block)
      raise NotImplementedError, "#{self.class.name} must implement #parse_file"
    end

    def normalize_symbol(value)
      v = value.to_s.strip
      return nil if v.empty? || v == "-" || v.casecmp("null").zero?

      v
    end

    def normalize_ncbi_id(value)
      Integer(value.to_s.strip)
    rescue ArgumentError, TypeError
      nil
    end

    def normalize_pmids(value)
      Array(value)
        .flat_map { |v| v.to_s.split(/[,;|\s]+/) }
        .map(&:strip)
        .reject(&:empty?)
        .select { |s| s.match?(/\A\d+\z/) }
        .uniq
    end

    # A source may be kept gzipped as downloaded (YEASTRACT+'s flat file).
    def open_tsv(path, &block)
      return Zlib::GzipReader.open(path, external_encoding: Encoding::UTF_8, &block) if path.to_s.end_with?(".gz")

      File.open(path, "r:bom|utf-8", &block)
    end

    def parse_header(io)
      line = io.gets
      raise "#{self.class.name}: empty file" if line.nil?

      header = line.chomp.split("\t").map(&:strip)
      header.each_with_index.to_h
    end
  end
end
