require "digest"
require "json"
require "fileutils"

# Only measured, completed benchmark runs can become public validation data.
# The offline harness owns raw data; Rails publishes its compact summaries.
class ValidationReport
  ARTIFACTS = %w[selection.csv transfer.csv accuracy.svg].freeze
  # The transfer ladders (bioservice/benchmarks/ladder_report.py) publish
  # beside the held-out run, so one never replaces the other.
  LADDER_ARTIFACTS = %w[transfer.csv rungs.csv cutoffs.csv accuracy.svg].freeze
  LADDER_DIRECTORY = "public/validation/ladders".freeze

  def self.load
    path = Rails.root.join("public/validation/summary.json")
    return nil unless path.file?

    data = JSON.parse(path.read)
    validate!(data)
    data
  rescue JSON::ParserError, ArgumentError => e
    Rails.logger.warn("Validation report unavailable: #{e.message}")
    nil
  end

  def self.validate!(data)
    unless data["schema_version"] == 1 && data["measurement"] == "measured" && data["status"] == "completed" &&
           %w[pilot held_out].include?(data["kind"]) && data["selection"].is_a?(Array) && data["transfer"].is_a?(Array) &&
           data["assemblies"].is_a?(Array) && data["assemblies"].any? && data["methods"].is_a?(Hash) &&
           data["software_versions"].is_a?(Hash) && data["title"].present? && data["limitations"].is_a?(Array) &&
           data["date"].present? && data["manifest_sha256"].to_s.match?(/\A[0-9a-f]{64}\z/)
      raise ArgumentError, "Expected a completed, measured V1/V2 summary with provenance"
    end
    raise ArgumentError, "Selection measurements are empty" unless data["selection"].any?
    data
  end

  def self.load_ladders
    path = Rails.root.join(LADDER_DIRECTORY, "summary.json")
    return nil unless path.file?

    validate_ladder!(JSON.parse(path.read))
  rescue JSON::ParserError, ArgumentError => e
    Rails.logger.warn("Transfer-ladder report unavailable: #{e.message}")
    nil
  end

  # A pilot report (not every pair run) is refused: cutoffs from part of the
  # ladders would read as the whole.
  def self.validate_ladder!(data)
    unless data["schema_version"] == 1 && data["measurement"] == "measured" && data["status"] == "completed" &&
           data["kind"] == "ladder" && data["complete"] == true && data["cutoffs"].is_a?(Array) && data["cutoffs"].any? &&
           data["rungs"].is_a?(Array) && data["rungs"].any? && data["transfer"].is_a?(Array) &&
           data["assemblies"].is_a?(Array) && data["assemblies"].any? && data["methods"].is_a?(Hash) &&
           data["software_versions"].is_a?(Hash) && data["title"].present? && data["limitations"].is_a?(Array) &&
           data["date"].present? && data["manifest_sha256"].to_s.match?(/\A[0-9a-f]{64}\z/)
      raise ArgumentError, "Expected a completed, measured transfer-ladder report covering every pair"
    end
    data
  end

  # "Saccharomyces cerevisiae ASM257140v2" for each accession the run names,
  # from the species and assembly name its manifest recorded.
  def self.assembly_labels(data)
    Array(data["assemblies"]).each_with_object({}) do |assembly, labels|
      next if assembly["accession"].blank?

      species = assembly.dig("taxonomy", "species")
      labels[assembly["accession"]] = { species: species, assembly: assembly["assembly_name"] } if species.present?
    end
  end

  # The most references any query chose among: at five or fewer, top-1 and
  # top-5 hits say little about choosing among the whole collection.
  def self.selection_informative?(data)
    Array(data["selection"]).map { |row| row["candidates"].to_i }.max.to_i > 5
  end

  def self.publish!(directory)
    directory = Pathname.new(directory).expand_path
    data = JSON.parse(directory.join("summary.json").read)
    ladder = data["kind"] == "ladder"
    ladder ? validate_ladder!(data) : validate!(data)
    artifacts = ladder ? LADDER_ARTIFACTS : ARTIFACTS
    artifacts.each do |name|
      path = directory.join(name)
      unless path.file? && Digest::SHA256.file(path).hexdigest == data.fetch("artifacts", {})[name]
        raise ArgumentError, "Benchmark artifact missing or checksum differs: #{name}"
      end
    end
    destination = Rails.root.join(ladder ? LADDER_DIRECTORY : "public/validation")
    FileUtils.mkdir_p(destination)
    artifacts.each { |name| FileUtils.cp(directory.join(name), destination.join(name)) }
    # Update the summary only after every supporting artifact has been copied.
    temporary = destination.join(".summary.json.tmp")
    temporary.write(JSON.pretty_generate(data) + "\n")
    File.rename(temporary, destination.join("summary.json"))
    destination
  end
end
