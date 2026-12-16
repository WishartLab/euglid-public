require "net/http"

# Downloads OMIM's four files with the lab's academic download key into
# `<knowledge root>/omim/<generated date>/` and points `omim/current` at that
# folder, which is where ReferenceKnowledgeSources reads `omim_genemap` from.
#
# Only genemap2.txt is loaded (OmimGenemap explains why). The other three are kept
# beside it as OMIM ships them: morbidmap.txt, to check against, and mimTitles.txt
# and mim2gene.txt, the title and identifier tables a reviewer reaches for.
#
# **The key is a secret and the files are licensed.** The key is read from
# OMIM_DOWNLOAD_KEY and never written to disk, a log, or an error message (OMIM
# puts it in the URL path). The folders are 0700 and the files 0600. OMIM keys
# expire: a refused download says so rather than leaving `current` on a
# half-written release.
class OmimFetcher
  PUBLIC_FILES = { "mim2gene.txt" => "https://omim.org/static/omim/data/mim2gene.txt" }.freeze
  KEYED_FILES = %w[genemap2.txt morbidmap.txt mimTitles.txt].freeze
  KEYED_URL = "https://data.omim.org/downloads/%<key>s/%<file>s".freeze
  USER_AGENT = "EUGLID OMIM reader".freeze
  COPYRIGHT = "Johns Hopkins University".freeze
  GENERATED = /\A#\s*Generated:\s*(\d{4}-\d{2}-\d{2})/
  REDIRECTS = 3

  class FetchFailed < StandardError; end

  def initialize(root:, key: ENV["OMIM_DOWNLOAD_KEY"], http: nil)
    @root = Pathname.new(root)
    @key = key.to_s.strip
    @http = http || method(:get)
  end

  def fetch!
    raise FetchFailed, "OMIM_DOWNLOAD_KEY is not set (the key from OMIM's download registration)" if @key.empty?

    FileUtils.mkdir_p(@root, mode: 0o700)
    incoming = @root.join(".incoming-#{Process.pid}")
    FileUtils.rm_rf(incoming)
    Dir.mkdir(incoming, 0o700)

    dates = urls.map do |file, url|
      body = @http.call(url)
      generated = check!(file, body)
      File.open(incoming.join(file), File::WRONLY | File::CREAT | File::EXCL, 0o600) { |io| io.write(body) }
      generated
    end.uniq
    raise FetchFailed, "OMIM's files disagree on their release date: #{dates.join(', ')}" unless dates.one?

    dated = @root.join(dates.first)
    FileUtils.rm_rf(dated)
    File.rename(incoming, dated)
    point_current_at(dates.first)
    dated
  ensure
    FileUtils.rm_rf(incoming) if incoming&.exist?
  end

  private

  def urls
    PUBLIC_FILES.merge(KEYED_FILES.to_h { |file| [ file, format(KEYED_URL, key: @key, file: file) ] })
  end

  # An expired or mistyped key does not always fail at the HTTP layer, so each
  # file has to look like OMIM's before it replaces anything: the copyright line
  # first, and the date it was generated.
  def check!(file, body)
    head = body.to_s.each_line.first(5)
    unless head.first.to_s.include?(COPYRIGHT)
      raise FetchFailed, "#{file} does not look like an OMIM file (no copyright line); is the download key still valid?"
    end

    head.filter_map { |line| line[GENERATED, 1] }.first ||
      raise(FetchFailed, "#{file} carries no '# Generated:' date")
  end

  # Swapped by rename, so a reader never sees `current` missing or half-made.
  def point_current_at(name)
    link = @root.join(".current-#{Process.pid}")
    FileUtils.rm_f(link)
    File.symlink(name, link)
    File.rename(link, @root.join("current"))
  end

  def get(url, redirects = REDIRECTS)
    uri = URI(url)
    response = Net::HTTP.start(uri.host, uri.port, use_ssl: uri.scheme == "https",
                                                   open_timeout: 30, read_timeout: 300) do |http|
      http.get(uri.request_uri, "User-Agent" => USER_AGENT)
    end
    if response.is_a?(Net::HTTPRedirection) && redirects.positive?
      return get(URI.join(url, response["location"]).to_s, redirects - 1)
    end
    raise FetchFailed, "#{redact(url)} answered #{response.code}" unless response.is_a?(Net::HTTPSuccess)

    response.body
  end

  def redact(text) = text.to_s.gsub(@key, "<OMIM_DOWNLOAD_KEY>")
end
