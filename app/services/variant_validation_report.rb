# The ACMG suggester's measured concordance with expert panels, for /validation
# (X2). Published only from a completed AcmgConcordance run, with the truth set,
# the pipeline release and the catalog releases it ran against, so the page can
# never show a number nobody measured.
class VariantValidationReport
  PATH = "public/validation/variants/summary.json".freeze

  def self.load
    path = Rails.root.join(PATH)
    return nil unless path.file?

    data = JSON.parse(path.read)
    validate!(data)
  rescue JSON::ParserError, ArgumentError => e
    Rails.logger.warn("Variant validation report unavailable: #{e.message}")
    nil
  end

  def self.validate!(data)
    unless data["schema_version"] == 1 && data["measurement"] == "measured" && data["truth_set"].is_a?(Hash) &&
           data.dig("result", "class", "n").to_i.positive? && data["result"]["criteria"].is_a?(Hash) &&
           data["date"].present? && data["pipeline"].is_a?(Hash)
      raise ArgumentError, "Expected a measured ACMG concordance summary with its truth set and pipeline"
    end
    data
  end

  def self.publish!(summary)
    validate!(summary)
    destination = Rails.root.join(PATH)
    FileUtils.mkdir_p(destination.dirname)
    temporary = destination.dirname.join(".summary.json.tmp")
    temporary.write(JSON.pretty_generate(summary) + "\n")
    File.rename(temporary, destination)
    destination
  end
end
