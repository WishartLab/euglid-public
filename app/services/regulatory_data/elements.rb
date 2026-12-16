require "open3"
require "timeout"

module RegulatoryData
  # Read-only indexed artifacts, like ReferenceSequence. No remote fetch occurs
  # on a browser request; the maintenance task installs a verified snapshot.
  class Elements
    class Unavailable < StandardError; end
    MAX_WINDOW = 1_000_000
    # Enough for every element in nearly any window the map can draw them in,
    # so the map and the table show the whole view from one response.
    PAGE_SIZE = 1_000
    ASSAYS = %w[DNase H3K4me3 H3K27ac CTCF].freeze

    def self.root
      Pathname.new(ENV.fetch("REGULATORY_ELEMENTS_DIR", Rails.root.join("data/regulatory/encode4").to_s))
    end

    def self.config
      JSON.parse(Rails.root.join("config/regulatory_elements.json").read)
    end

    def self.tool(name)
      ENV.fetch(name == "bigBedToBed" ? "BIGBED_TO_BED" : "BIGBED_INFO", Rails.root.join("data/tools", name).to_s)
    end

    def self.run(*args)
      Open3.popen3(*args) do |stdin, stdout, stderr, thread|
        stdin.close
        error_reader = Thread.new { stderr.read }
        begin
          output = Timeout.timeout(15) { stdout.read.tap { thread.value } }
          raise Unavailable, "Unable to read the installed ENCODE artifact." unless thread.value.success?
          output
        rescue Timeout::Error
          Process.kill("KILL", thread.pid) rescue nil
          raise Unavailable, "ENCODE artifact query timed out. Try a smaller region."
        ensure
          error_reader.join
        end
      end
    rescue Errno::ENOENT
      raise Unavailable, "ENCODE reader is unavailable. Install the UCSC BigBed utilities."
    end

    def initialize(genome, params = {})
      @genome = genome
      @params = params.to_h.stringify_keys
    end

    def call
      config = self.class.config
      supported = config.fetch("accessions").include?(@genome.accession_number)
      metadata = { supported: supported, available: false, assembly: config["assembly"], max_window: MAX_WINDOW }
      return metadata.merge(message: "ENCODE4 elements are currently installed for GRCh38.p14 only.") unless supported

      manifest_path = self.class.root.join("manifest.json")
      return metadata.merge(message: "ENCODE4 elements have not been installed. Run regulatory:install_elements.") unless manifest_path.file?

      @manifest = JSON.parse(manifest_path.read)
      raise Unavailable, "ENCODE manifest assembly mismatch." unless @manifest["assembly"] == config["assembly"]
      metadata.merge!(available: true, source_snapshot: @manifest["source_snapshot"], installed_at: @manifest["installed_at"],
                      element_count: @manifest["element_count"], sources: @manifest.fetch("sources").map { |s| s.except("file") })
      return metadata if @params["gene"].blank? && @params["contig"].blank?

      chromosome, start_pos, stop_pos, gene = resolve_region
      raise ArgumentError, "Choose a region of at most 1,000,000 bases." if stop_pos - start_pos + 1 > MAX_WINDOW
      raise ArgumentError, "Region is outside this chromosome." unless start_pos >= 1 && stop_pos >= start_pos && stop_pos <= chromosome.sequence_length
      expected_length = @manifest.fetch("chromosomes")[chromosome.ucsc_name]
      raise ArgumentError, "This chromosome does not match the ENCODE GRCh38 reference." unless expected_length == chromosome.sequence_length

      source_id = @params["biosample"].presence || "registry"
      registry = read_rows("registry", chromosome.ucsc_name, start_pos, stop_pos)
      rows = if source_id == "registry"
        registry.map { |row| row.merge(registry_class: row[:class]) }
      else
        integrated = registry.index_by { |row| row[:id] }
        read_rows(source_id, chromosome.ucsc_name, start_pos, stop_pos).map do |row|
          original = integrated[row[:id]]
          unless original && original.values_at(:start, :stop) == row.values_at(:start, :stop)
            raise Unavailable, "ENCODE registry and biosample coordinates disagree."
          end
          row.merge(registry_class: original[:class], registry_scores: original[:scores])
        end
      end
      classes = rows.map { |row| row[:class] }.uniq.sort
      rows.select! { |row| row[:class] == @params["class"] } if @params["class"].present?
      rows.reject! { |row| row[:class] == "Low-DNase" } if @params["accessible_only"] == "1"
      offset = Integer(@params.fetch("offset", 0))
      raise ArgumentError, "Invalid page offset." if offset.negative?
      bins = Array.new(80, 0)
      rows.each do |row|
        center = ((row[:start] + row[:stop]) / 2.0).clamp(start_pos, stop_pos)
        index = ((center - start_pos) * bins.length / (stop_pos - start_pos + 1)).floor
        bins[index] += 1
      end
      nearby = @genome.genes.where(chromosome_accession: chromosome.chr_accession)
                      .where("start <= ? AND stop >= ? AND start > 0", stop_pos, start_pos)
                      .distinct.order(:start).limit(101).pluck(:symbol, :start, :stop)
      metadata.merge(region: { contig: chromosome.chr_accession, ucsc: chromosome.ucsc_name, chromosome_length: chromosome.sequence_length,
                               start: start_pos, stop: stop_pos, gene: gene },
                     biosample: source_id, classes: classes, total: rows.length, offset: offset, page_size: PAGE_SIZE,
                     has_more: offset + PAGE_SIZE < rows.length, elements: rows.slice(offset, PAGE_SIZE) || [], density: bins,
                     genes: nearby.first(100).map { |symbol, from, to| { symbol: symbol, start: from, stop: to } }, genes_truncated: nearby.length > 100)
    end

    private

    def resolve_region
      if @params["gene"].present?
        term = @params["gene"].strip
        chromosomes = @genome.chromosomes.where(ucsc_name: @manifest.fetch("chromosomes").keys).index_by(&:chr_accession)
        loci = @genome.genes.where("LOWER(symbol) = ? OR CAST(gene_id AS text) = ?", term.downcase, term)
                      .where(chromosome_accession: chromosomes.keys).where("start > 0 AND stop >= start")
                      .distinct.pluck(:chromosome_accession, :start, :stop, :symbol)
                      .select { |chr, _, stop, _| stop <= chromosomes.fetch(chr).sequence_length }
        raise ArgumentError, "Gene not found on the primary chromosomes. Use an exact symbol or NCBI Gene ID." if loci.empty?
        raise ArgumentError, "Gene has multiple loci. Choose a chromosome and coordinates." unless loci.length == 1
        chr, from, to, symbol = loci.first
        chromosome = chromosomes.fetch(chr)
        [ chromosome, [ from - 25_000, 1 ].max, [ to + 25_000, chromosome.sequence_length ].min, symbol ]
      else
        chromosome = @genome.chromosomes.find_by(chr_accession: @params["contig"])
        raise ArgumentError, "Unknown chromosome." unless chromosome
        [ chromosome, Integer(@params.fetch("start", "")), Integer(@params.fetch("stop", "")), nil ]
      end
    end

    def read_rows(id, chrom, start_pos, stop_pos)
      source = @manifest.fetch("sources").find { |entry| entry["id"] == id }
      raise ArgumentError, "Unknown biosample." unless source
      filename = source.fetch("file")
      raise Unavailable, "Invalid ENCODE artifact path." unless filename.match?(/\A[a-z0-9_-]+\.bb\z/)
      path = self.class.root.join(filename)
      raise Unavailable, "ENCODE artifact is missing. Run regulatory:install_elements." unless path.file?
      output = self.class.run(self.class.tool("bigBedToBed"), "-chrom=#{chrom}", "-start=#{start_pos - 1}", "-end=#{stop_pos}", path.to_s, "stdout")
      output.each_line.map { |line| self.class.parse_row(line, chrom) }.sort_by { |row| [ row[:start], row[:id] ] }
    end

    def self.parse_row(line, chromosome)
      cols = line.chomp.split("\t")
      raise Unavailable, "Unexpected ENCODE4 BED schema." unless cols.length == 14 && cols[0] == chromosome && cols[3].match?(/\AEH38E\d+\z/)
      from, to = Integer(cols[1]) + 1, Integer(cols[2])
      raise Unavailable, "Invalid ENCODE interval." unless from.positive? && to >= from
      values = cols[10, 4].map { |value| Float(value) }
      raise Unavailable, "Invalid ENCODE signal." unless values.all?(&:finite?)
      { id: cols[3], start: from, stop: to, class: cols[9], scores: ASSAYS.zip(values).to_h }
    rescue ArgumentError
      raise Unavailable, "Malformed ENCODE4 BED record."
    end
  end
end
