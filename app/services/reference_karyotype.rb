require "net/http"
require "zlib"
require "stringio"
require "digest"
require "tempfile"

# A local artifact per reference. Only the collection task contacts UCSC.
class ReferenceKaryotype
  CATALOG = "https://api.genome.ucsc.edu/list/ucscGenomes"
  DOWNLOAD = "https://hgdownload.soe.ucsc.edu/goldenPath"
  class Unavailable < StandardError; end

  def self.path(accession)
    return unless accession.match?(/\AGC[AF]_\d+\.\d+\z/)
    Pathname.new(ENV["DATA_DIR"].presence || Rails.root.join("data")).join("karyotypes", "#{accession}.json")
  end

  def self.read(accession)
    file = path(accession)
    JSON.parse(file.read) if file&.file?
  end

  def fetch(url)
    uri = URI(url)
    response = Net::HTTP.start(uri.host, uri.port, use_ssl: true, open_timeout: 10, read_timeout: 60) { |http| http.get(uri.request_uri) }
    response.value
    response.body
  end

  def database(genome, override: nil)
    @catalog ||= JSON.parse(fetch(CATALOG)).fetch("ucscGenomes")
    if override
      raise ArgumentError, "Unknown UCSC database #{override}" unless @catalog.key?(override)
      return override
    end

    accessions = [ genome.accession_number, genome.paired_accession ].compact
    exact = @catalog.select { |_db, meta| (meta["sourceName"].to_s.scan(/GC[AF]_\d+\.\d+/) & accessions).any? }
    return exact.keys.first if exact.one?

    # A UCSC database can span patch releases (e.g. hg38). Require the
    # published build name and species here, and verify sequences below.
    build = genome.assembly_info.to_h["assembly_name"].to_s.sub(/\.p\d+\z/i, "")
    matches = @catalog.select do |_db, meta|
      next if build.empty? || meta["scientificName"] != genome.species
      meta["description"].to_s.include?("(#{build}/")
    end
    return matches.keys.first if matches.one?
    raise Unavailable, "no unique UCSC build match"
  end

  def collect(genome, db)
    raise ArgumentError, "Invalid UCSC database" unless db.match?(/\A[A-Za-z0-9][A-Za-z0-9_.-]*\z/)
    url = "#{DOWNLOAD}/#{db}/database/cytoBand.txt.gz"
    begin
      compressed = fetch(url)
    rescue Net::HTTPClientException => e
      raise unless e.response.code == "404"
      raise Unavailable, "UCSC #{db} has no cytoBand table"
    end
    by_chrom = parse_bands(Zlib::GzipReader.wrap(StringIO.new(compressed), &:read))
    raise Unavailable, "UCSC #{db} has no named bands" if by_chrom.empty?

    base = "#{DOWNLOAD}/#{db}/bigZips/#{db}"
    sizes = fetch("#{base}.chrom.sizes").lines.to_h { |line| line.split }
    aliases = fetch("#{base}.chromAlias.txt").lines
    chromosomes = match_chromosomes(genome, by_chrom, sizes, aliases)
    raise Unavailable, "no matching versioned nuclear chromosome accessions" if chromosomes.empty?
    { assembly: genome.accession_number, database: db, source_url: url, sha256: Digest::SHA256.hexdigest(compressed),
      collected_at: Time.now.utc.iso8601, chromosomes: chromosomes }
  end

  def match_chromosomes(genome, by_chrom, sizes, aliases)
    header = aliases.shift.to_s
    # UCSC publishes both column-specific and variable-width alias files.
    # Both start with the UCSC sequence name, followed by its aliases.
    raise "Missing UCSC chromosome alias header" unless header.match?(/\A#\s*(?:ucsc|sequenceName)\s/i)

    # Never load the chromosome sequence column when matching accessions.
    contigs = genome.chromosomes.pluck(:chr_accession, :genbank_accession, :sequence_length, :role, :molecule_type, :assembly_unit)
    by_id = Hash.new { |hash, key| hash[key] = [] }
    contigs.each do |id, genbank, length, role, type, unit|
      next if id.blank?
      next if role.present? && role != "assembled-molecule"
      next if type.present? && type != "Chromosome"
      next if unit.present? && unit != "Primary Assembly"
      [ id, genbank ].compact.each { |key| by_id[key] << [ id, length ] }
    end

    chromosomes = {}
    aliases.each do |line|
      fields = line.chomp.split("\t", -1)
      chrom = fields.shift
      bands = by_chrom[chrom]
      next unless bands
      matches = fields.grep(/\.\d+\z/).flat_map { |key| by_id.fetch(key, []) }.uniq
      next if matches.empty?
      raise "Conflicting chromosome aliases for #{chrom}" unless matches.one?
      id, length = matches.first
      size = Integer(sizes.fetch(chrom))
      raise "#{chrom} length mismatch for #{id}" unless size == length && bands.last[1] <= size
      raise "Duplicate mapping for #{id}" if chromosomes.key?(id)
      chromosomes[id] = { name: chrom.delete_prefix("chr"), length: size, bands: bands }
    end
    chromosomes
  end

  def parse_bands(text)
    groups = {}
    text.each_line do |line|
      chrom, left, right, name, stain = line.chomp.split("\t", -1)
      raise "Malformed cytoband row" if stain.nil?
      next if name.empty?
      raise "Invalid cytoband identifier" unless name.match?(/\A[A-Za-z0-9_.()+:-]+\z/) && chrom.match?(/\A[A-Za-z0-9_.-]+\z/)
      raise "Invalid stain for #{chrom} #{name}" unless stain.match?(/\A(?:acen|stalk|gvar|gneg|gpos(?:25|33|50|66|75|100)|n\/a)\z/)
      start = Integer(left, 10) + 1
      stop = Integer(right, 10)
      raise "Invalid interval for #{chrom} #{name}" unless start.positive? && stop >= start
      (groups[chrom] ||= []) << [ start, stop, name, stain ]
    end
    groups.each do |chrom, bands|
      bands.sort_by!(&:first)
      raise "Overlapping bands on #{chrom}" if bands.each_cons(2).any? { |a, b| a[1] >= b[0] }
    end
    groups
  end

  def write(data)
    path = self.class.path(data.fetch(:assembly))
    FileUtils.mkdir_p(path.dirname)
    Tempfile.create([ "karyotype-", ".tmp" ], path.dirname) do |file|
      file.write(JSON.generate(data))
      file.chmod(0o644)
      file.close
      File.rename(file.path, path)
    end
  end
end
