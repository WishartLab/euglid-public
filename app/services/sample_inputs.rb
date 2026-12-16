# The sample inputs offered beside each submission form (config/sample_inputs.yml).
#
# A sample is offered only while its file sits in public/examples with exactly
# the configured size, so a missing or half-copied file hides the form's
# "Load sample data" button rather than handing a submitter a broken upload.
# The size check is a stat per request; `rake samples:verify` reads the bytes
# and compares checksums.
class SampleInputs
  CONFIG = Rails.root.join("config/sample_inputs.yml")
  URL_PREFIX = "/examples".freeze
  KINDS = %w[fasta human_vcf eukaryote_vcf].freeze
  # The keys the browser gets; the checksum stays on the server.
  BROWSER_KEYS = %w[title description source source_url minutes example_note samples phenotype_terms reference_accession].freeze

  Entry = Struct.new(:kind, :settings, :directory, keyword_init: true) do
    def file = settings.fetch("file")
    def bytes = Integer(settings.fetch("bytes"))
    def sha256 = settings.fetch("sha256")
    def path = directory.join(file)
    def url = "#{URL_PREFIX}/#{ERB::Util.url_encode(file)}"

    def present?
      path.file? && path.size == bytes
    end

    def to_browser
      settings.slice(*BROWSER_KEYS).merge("file" => file, "bytes" => bytes, "url" => url)
    end
  end

  def self.for_browser(kinds = KINDS) = new.for_browser(kinds)

  # The measured minutes to results for a kind, for pages that quote them (the
  # tutorials), so the figure lives only in the config.
  def self.minutes(kind) = new.minutes(kind)

  def initialize(config: CONFIG, directory: Rails.public_path.join("examples"))
    @config = config
    @directory = Pathname(directory)
  end

  def entries
    @entries ||= load_config.filter_map do |kind, settings|
      next unless KINDS.include?(kind)

      Entry.new(kind: kind, settings: settings, directory: @directory)
    end
  end

  # { "fasta" => {...}, ... } for the kinds asked for whose files are present.
  def for_browser(kinds = KINDS)
    entries.select { |entry| kinds.include?(entry.kind) && entry.present? }
           .to_h { |entry| [ entry.kind, entry.to_browser ] }
  end

  def minutes(kind)
    value = entries.find { |entry| entry.kind == kind.to_s }&.settings&.fetch("minutes", nil)
    value && Integer(value)
  end

  # One line per sample: ok, missing, wrong size, or wrong checksum.
  def verify
    entries.map do |entry|
      problem =
        if !entry.path.file? then "missing (copy it to #{entry.path})"
        elsif entry.path.size != entry.bytes then "#{entry.path.size} bytes, expected #{entry.bytes}"
        elsif Digest::SHA256.file(entry.path).hexdigest != entry.sha256 then "sha256 differs from config/sample_inputs.yml"
        end
      { kind: entry.kind, file: entry.file, ok: problem.nil?, problem: problem }
    end
  end

  private

  def load_config
    return {} unless File.exist?(@config)

    YAML.safe_load_file(@config) || {}
  end
end
