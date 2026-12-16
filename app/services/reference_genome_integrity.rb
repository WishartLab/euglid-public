require "json"
require "zlib"

# The sequence report describes the displayed chromosomes and organelles. Its
# total assembly length also includes unplaced scaffolds and is not a build gate.
class ReferenceGenomeIntegrity
  class Invalid < StandardError; end

  def self.validate_artifacts!(data, artifacts)
    %w[chromosomes_jsonl genes_jsonl transcripts_jsonl].each do |key|
      raise Invalid, "Reference integrity: missing #{key} artifact" unless artifacts[key].present? && File.file?(artifacts[key])
    end
    check = new(nil, info: data["assembly_info"], stats: data["assembly_stats"])
    raise Invalid, "Reference integrity: NCBI sequence manifest is missing; rebuild the reference" unless check.manifest?

    rows = File.foreach(artifacts.fetch("chromosomes_jsonl")).filter_map do |line|
      JSON.parse(line) unless line.strip.empty?
    end
    check.validate_sequences!(rows.map { |r| [ r["chr_accession"], r["sequence_length"] ] }, "chromosome artifact")
    check.validate_retained!(data)
  rescue JSON::ParserError, KeyError, TypeError, Zlib::Error, SystemCallError => e
    raise Invalid, "Reference integrity: unreadable build artifact (#{e.message})"
  end

  def validate_retained!(data)
    map_path = data["cgview_json_path"]
    fai_path = data["reference_fai_path"]
    fasta_path = data["reference_fasta_path"]
    [ map_path, fai_path, fasta_path ].each do |path|
      raise Invalid, "Reference integrity: map or reference FASTA/index is missing" unless path.present? && File.file?(path) && File.size(path).positive?
    end
    raw = map_path.end_with?(".gz") ? Zlib::GzipReader.open(map_path, &:read) : File.read(map_path)
    contigs = JSON.parse(raw).fetch("cgview").fetch("sequence").fetch("contigs")
    validate_sequences!(contigs.map { |c| [ c["name"], c["length"] ] }, "map")
    validate_sequences!(File.readlines(fai_path).map { |line| line.split("\t").first(2) }, "FASTA index")
  rescue JSON::ParserError, KeyError, TypeError, Zlib::Error, SystemCallError => e
    raise Invalid, "Reference integrity: unreadable build artifact (#{e.message})"
  end

  def initialize(genome, info: nil, stats: nil)
    @genome = genome
    @info = info || genome&.assembly_info || {}
    @stats = stats || genome&.assembly_stats || {}
  end

  def manifest?
    manifest.is_a?(Hash) && manifest["schema_version"] == 1 && manifest["sequences"].is_a?(Array) && manifest["sequences"].any?
  end

  def validate_sequences!(rows, label)
    expected = expected_sequences
    raise Invalid, "Reference integrity: invalid sequence manifest" unless expected.all? { |r| r.is_a?(Hash) && r["accession"].present? }
    aliases = expected.each_with_object({}) do |record, index|
      Array(record["aliases"]).each { |accession| index[accession] = record["accession"] }
      index[record["accession"]] = record["accession"]
    end
    lengths = expected.to_h { |r| [ r.fetch("accession"), Integer(r.fetch("length")) ] }
    raise Invalid, "Reference integrity: invalid sequence manifest" unless lengths.size == expected.size && lengths.values.all?(&:positive?)
    found = {}
    rows.each do |accession, length|
      canonical = aliases[accession]
      raise Invalid, "Reference integrity: unexpected or duplicate #{label} sequence #{accession}" unless canonical && !found.key?(canonical)
      raise Invalid, "Reference integrity: #{label} length differs for #{accession}" unless Integer(length.to_s, exception: false) == lengths[canonical]
      found[canonical] = length
    end
    missing = lengths.keys - found.keys
    raise Invalid, "Reference integrity: #{label} missing #{missing.size} assembled molecule(s): #{missing.first(20).join(', ')}" if missing.any?
    true
  rescue ArgumentError, KeyError, TypeError
    raise Invalid, "Reference integrity: invalid sequence manifest"
  end

  # Read-only and bounded to chromosome metadata. Older builds with no saved
  # sequence manifest are checked against NCBI's nuclear chromosome count.
  # Unknown is not a claim of completeness.
  def audit(check_artifacts: false)
    chromosomes = @genome.chromosomes.pluck(:chr_accession, :sequence_length, :molecule_type)
    nuclear = chromosomes.reject { |_, _, molecule| Chromosome::ORGANELLE_MOLECULE_TYPES.include?(molecule) }
    expected_nuclear = manifest? ? expected_sequences.count { |r| !Chromosome::ORGANELLE_MOLECULE_TYPES.include?(r["molecule_type"]) } : @stats["total_number_of_chromosomes"]
    placed = chromosomes.sum { |_, length, _| length.to_i }
    expected_length = manifest? ? expected_sequences.sum { |r| r["length"].to_i } : nil
    status = "unknown"
    reason = "Sequence manifest not recorded"
    if manifest?
      begin
        validate_sequences!(chromosomes.map { |a, l, _| [ a, l ] }, "database")
        validate_retained!(@genome.attributes) if check_artifacts
        status, reason = "verified", check_artifacts ? "Database, map and FASTA index agree with NCBI" : "All assembled molecule accessions and lengths agree"
      rescue Invalid => e
        status, reason = "failed", e.message
      end
    elsif chromosomes.empty?
      status, reason = "failed", "No chromosome rows were persisted"
    elsif expected_nuclear.to_i.positive? && nuclear.size != expected_nuclear.to_i
      status, reason = "failed", "Expected #{expected_nuclear} nuclear chromosomes; found #{nuclear.size}"
    elsif chromosomes.any? { |_, length, _| length.nil? || length.to_i <= 0 }
      status, reason = "failed", "Chromosome lengths are missing or invalid"
    end
    {
      "reference_integrity" => status, "reference_integrity_reason" => reason,
      "expected_nuclear_chromosomes" => expected_nuclear, "nuclear_chromosome_rows" => nuclear.size,
      "placed_length" => placed, "expected_placed_length" => expected_length
    }
  end

  def validate_database!
    validate_sequences!(@genome.chromosomes.pluck(:chr_accession, :sequence_length), "database")
  end

  private

  def manifest
    @info["reference_sequences"]
  end

  def expected_sequences
    raise Invalid, "Reference integrity: invalid sequence manifest" unless manifest?
    manifest.fetch("sequences")
  end
end
