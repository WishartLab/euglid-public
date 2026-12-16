require "json"
require "net/http"

# Downloads the ClinGen CSpec registry's released specifications into one file
# the knowledge loader reads (`rake annotations:fetch_cspec`; ClingenSpecification).
#
# The registry lists every specification at /api/svis and serves each one's
# criteria at /api/SequenceVariantInterpretation/id/<id>?detail=high. Only the
# released ones are fetched, one at a time with a pause, and written whole: the
# loader compiles them, so a change in how a rule is read needs no new download.
class ClingenSpecificationFetcher
  LIST = "#{ClingenSpecification::REGISTRY}/api/svis?detail=high".freeze
  DOCUMENT = "#{ClingenSpecification::REGISTRY}/api/SequenceVariantInterpretation/id/%s?detail=high".freeze
  USER_AGENT = "EUGLID CSpec reader".freeze
  PAUSE = 0.5

  class FetchFailed < StandardError; end

  def initialize(root:, http: nil, pause: PAUSE)
    @root = Pathname.new(root)
    @http = http || method(:get)
    @pause = pause
  end

  # Writes <root>/<date>/cspec-released.json and copies it to
  # <root>/cspec-released.json; returns the current file's path.
  def fetch!(date: Time.current.utc.to_date.iso8601)
    listing = JSON.parse(@http.call(LIST)).fetch("data")
    released = listing.select { |entry| entry["status"] == ClingenSpecification::RELEASED }
    raise FetchFailed, "the registry listed no released specifications" if released.empty?

    documents = released.map do |entry|
      id = entry.fetch("@id").to_s.split("/").last
      sleep(@pause) if @pause.positive?
      JSON.parse(@http.call(format(DOCUMENT, id))).then { |body| body["data"] || body }
    end
    snapshot = {
      # The loader takes the release from the first lines (ReferenceKnowledgeLoader#source_version).
      "version" => "ClinGen CSpec released specifications, fetched #{date}",
      "fetched_at" => Time.current.utc.iso8601, "registry" => ClingenSpecification::REGISTRY,
      "specifications" => documents.size, "documents" => documents
    }
    dated = @root.join(date, "cspec-released.json")
    FileUtils.mkdir_p(dated.dirname)
    dated.write(JSON.pretty_generate(snapshot) + "\n")
    current = @root.join("cspec-released.json")
    FileUtils.cp(dated, current)
    current
  end

  private

  def get(url)
    uri = URI(url)
    response = Net::HTTP.start(uri.host, uri.port, use_ssl: uri.scheme == "https", open_timeout: 30, read_timeout: 120) do |http|
      http.get(uri.request_uri, "User-Agent" => USER_AGENT, "Accept" => "application/json")
    end
    raise FetchFailed, "#{url} answered #{response.code}" unless response.is_a?(Net::HTTPSuccess)

    response.body
  end
end
