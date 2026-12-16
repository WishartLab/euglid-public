require "json"
require "net/http"

# HTTP to Wikipedia's REST API and the Wikimedia Commons API for
# `rake species:fetch_cards`, following Wikimedia's API etiquette: a User-Agent
# that names the client and where to reach it (the site, not a person), requests
# spaced across every worker thread, and a 429 or 503 answered by waiting as
# long as Retry-After asks before trying again.
class WikimediaClient
  USER_AGENT = "EUGLID/1.0 (https://euglid.ca; species cards for the reference genome browser)".freeze
  MIN_INTERVAL = 0.25 # seconds between request starts, across threads
  ATTEMPTS = 5
  MAX_IMAGE_BYTES = 3 * 1024 * 1024

  class Error < StandardError; end
  class NotFound < Error; end
  # An image over MAX_IMAGE_BYTES (an animated GIF's thumbnail, say).
  class TooLarge < Error; end

  @pace = Mutex.new
  @next_start = 0.0

  class << self
    # Wait for this request's turn: one start per MIN_INTERVAL across threads.
    def pace
      @pace.synchronize do
        now = Process.clock_gettime(Process::CLOCK_MONOTONIC)
        wait = @next_start - now
        sleep(wait) if wait.positive?
        @next_start = [ now, @next_start ].max + MIN_INTERVAL
      end
    end
  end

  # Parsed JSON, or NotFound for a 404.
  def json(url)
    JSON.parse(get(url, accept: "application/json").body)
  end

  # [bytes, content_type] for an image no larger than MAX_IMAGE_BYTES.
  def image(url)
    response = get(url, accept: "image/*")
    type = response["content-type"].to_s.split(";").first.to_s.strip
    raise Error, "#{url} is #{type.presence || 'untyped'}, not an image" unless type.start_with?("image/")
    raise TooLarge, "#{url} is larger than #{MAX_IMAGE_BYTES} bytes" if response.body.bytesize > MAX_IMAGE_BYTES

    [ response.body, type ]
  end

  private

  def get(url, accept:, redirects: 3)
    uri = URI(url)
    ATTEMPTS.times do |attempt|
      self.class.pace
      request = Net::HTTP::Get.new(uri)
      request["User-Agent"] = USER_AGENT
      request["Accept"] = accept
      response = Net::HTTP.start(uri.host, uri.port, use_ssl: uri.scheme == "https",
                                 open_timeout: 15, read_timeout: 60) { |http| http.request(request) }
      case response
      when Net::HTTPSuccess then return response
      when Net::HTTPRedirection
        raise Error, "too many redirects for #{url}" if redirects.zero?

        return get(URI.join(url, response["location"]).to_s, accept: accept, redirects: redirects - 1)
      when Net::HTTPNotFound then raise NotFound, url
      when Net::HTTPTooManyRequests, Net::HTTPServiceUnavailable
        sleep(retry_after(response, attempt))
      else
        raise Error, "#{url} answered HTTP #{response.code}"
      end
    end
    raise Error, "#{url} was still rate limited after #{ATTEMPTS} attempts"
  end

  def retry_after(response, attempt)
    seconds = Integer(response["retry-after"], exception: false)
    (seconds || 2**(attempt + 1)).clamp(1, 120)
  end
end
