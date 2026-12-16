require "digest"

# Finds a catalogue species' card (SpeciesProfile): the lead of its English
# Wikipedia article and, when that article's image is on Wikimedia Commons
# under a free licence (SpeciesProfile::FREE_IMAGE_LICENCE), a 480 px copy of
# it with its author and licence. `rake species:fetch_cards` runs it.
#
# A catalogue name may carry a strain ("Aspergillus fumigatus Af293") or a
# remark ("Plasmodium adleri (nom. inval.)"); the article is looked up under the
# infraspecific name when there is a rank marker, then the two-word species.
# An article counts only if it is about that species: its title or text names
# it, its Wikidata item's taxon name (P225) is it, or its taxobox gives it as
# the binomial name. Wikipedia resolves a redirect itself and its summaries drop
# parentheses, so "Zea mays" arrives as "Maize, also known as corn, ..." and
# only Wikidata says which taxon that is. "Bos taurus" arrives as "Cattle are
# large, ..." on an item for the animal, not the taxon (as "Homo sapiens" does
# on "Human"), and only the taxobox names it. A species page that redirects to
# its genus has the genus's taxon name and no binomial.
#
# A renamed species is found through the names NCBI also files it under
# (genomes.other_names): "Candidozyma auris" has the article "Candida auris".
# Those names are looked up when the current one has no article, and they count
# only against a taxon name (Wikidata's, or the taxobox's binomial or trinomial
# name), never against a title or text, since NCBI's list also holds common
# names. A related species ("Potato" for Solanum stenotomum) is not among them.
class SpeciesCardFetcher
  SUMMARY = "https://en.wikipedia.org/api/rest_v1/page/summary/%s?redirect=true".freeze
  TAXON_NAMES = "https://www.wikidata.org/w/api.php?action=wbgetclaims&format=json&property=P225&entity=%s".freeze
  # The article's lead section as HTML, which holds its taxobox.
  LEAD = "https://en.wikipedia.org/w/api.php?action=parse&format=json&formatversion=2" \
         "&prop=text&section=0&redirects=1&page=%s".freeze
  COMMONS = "https://commons.wikimedia.org/w/api.php?action=query&format=json&formatversion=2" \
            "&prop=imageinfo&iiprop=url%%7Cextmetadata&iiurlwidth=%d&titles=%s".freeze
  # Commons files, served from either host; a local wiki's own files (fair use)
  # live under /wikipedia/en/ instead.
  COMMONS_UPLOAD = %r{\Ahttps://(?:upload|thumb)\.wikimedia\.org/wikipedia/commons/}
  THUMB_WIDTH = 480
  IMAGE_TYPES = %w[image/jpeg image/png image/gif image/webp].freeze
  RANK_MARKERS = %w[subsp. var. f.].freeze
  MAX_SYNONYM_LOOKUPS = 5
  NO_IMAGE = { image_page_url: nil, image_author: nil, image_licence: nil, image_licence_url: nil,
               image_content_type: nil, image_width: nil, image_height: nil, image_sha256: nil,
               image_data: nil }.freeze

  # Fetch every name on `workers` threads, record each card, and return the
  # tally by outcome. `report` receives a line per species.
  # `synonyms` maps a name to the other names NCBI files it under.
  def self.run(names, synonyms: {}, workers: 4, report: ->(_line) { })
    fetcher = new
    queue = Queue.new
    names.each { |name| queue << name }
    queue.close
    tally = Hash.new(0)
    lock = Mutex.new
    threads = Array.new([ workers, 1 ].max) do
      Thread.new do
        while (name = queue.pop)
          Rails.application.executor.wrap do
            attributes = fetcher.call(name, synonyms: synonyms.fetch(name, []))
            profile = SpeciesProfile.record!(name, attributes)
            outcome = profile.status == "found" ? (profile.image? ? "found_with_image" : "found_text_only") : profile.status
            lock.synchronize do
              tally[outcome] += 1
              report.call([ outcome.ljust(16), name, attributes[:error] ].compact.join("  "))
            end
          end
        end
      end
    end
    threads.each(&:join)
    tally
  end

  # The names to look an article up under, most specific first.
  def self.candidates(species)
    name = species.to_s.gsub(/\s*\([^)]*\)/, " ").squish
    words = name.split
    return [] if words.size < 2

    infraspecific = words.first(4).join(" ") if words.size >= 4 && RANK_MARKERS.include?(words[2])
    [ infraspecific, words.first(2).join(" ") ].compact.uniq
  end

  # A scientific name without its authority: "Penicillium rugulosum Thom 1910"
  # is "Penicillium rugulosum", "Equus ferus caballus" stays whole. nil for a
  # name not scientific in form (a common name, an unnamed "Candida sp. X") or
  # one with a tail that is not an authority (a year, an abbreviation or a
  # parenthesis), such as the informal "Anopheles gambiae M" (the M form).
  SCIENTIFIC_NAME = /\A([A-Z][a-z-]+ (?:× ?)?(?!sp\.)[a-z][a-z-]+(?: (?:(?:subsp\.|var\.|f\.) )?[a-z][a-z-]+)?)(?: (.+))?\z/
  AUTHORITY = /\d{4}\z|\.|\A\(/
  def self.scientific_name(name)
    match = name.to_s.squish.match(SCIENTIFIC_NAME) or return nil
    match[1] if match[2].nil? || match[2].match?(AUTHORITY)
  end

  # The names among NCBI's for a species worth looking an article up under,
  # less those already tried.
  def self.synonym_lookups(synonyms, except: [])
    synonyms.filter_map { |name| scientific_name(name) }.uniq - except
  end

  def initialize(client: WikimediaClient.new)
    @client = client
    # Strains of one species share its article and image: fetch them once.
    @summaries = Concurrent::Map.new
    @images = Concurrent::Map.new
    @taxa = Concurrent::Map.new
    @taxoboxes = Concurrent::Map.new
  end

  # SpeciesProfile attributes for one catalogue species name. A network or
  # service failure is { status: "failed", error: }, never an exception.
  def call(species, synonyms: [])
    own = self.class.candidates(species)
    taxa = (own + synonyms + synonyms.filter_map { |name| self.class.scientific_name(name) }).to_set { |name| normalize(name) }
    lookups = own.map { |name| [ name, true ] } +
              self.class.synonym_lookups(synonyms, except: own).first(MAX_SYNONYM_LOOKUPS).map { |name| [ name, false ] }
    lookups.each do |name, by_name|
      summary = summary(name)
      next unless summary && describes?(summary, by_name ? name : nil, taxa)

      return { status: "found", matched_name: name, article_title: summary["title"],
               article_url: summary.dig("content_urls", "desktop", "page"),
               article_revision: Integer(summary["revision"], exception: false),
               extract: summary["extract"].to_s.strip, error: nil }.merge(image(summary))
    end
    { status: "not_found", error: nil }
  rescue WikimediaClient::Error, JSON::ParserError, SystemCallError, Timeout::Error, OpenSSL::SSL::SSLError => e
    { status: "failed", error: "#{e.class}: #{e.message}".truncate(500) }
  end

  private

  def summary(name)
    found = @summaries.compute_if_absent(name) do
      @client.json(format(SUMMARY, ERB::Util.url_encode(name.tr(" ", "_"))))
    rescue WikimediaClient::NotFound
      false
    end
    found || nil
  end

  # Whether the article is about the species: its title or text names `name`
  # (nil for a name that is not the catalogue's own), or a taxon name it gives
  # is one of `taxa`.
  def describes?(summary, name, taxa)
    return false unless summary["type"] == "standard" && summary["extract"].present?

    if name
      wanted = normalize(name)
      return true if normalize(summary["title"]) == wanted || normalize(summary["extract"]).include?(wanted)
    end

    item = summary["wikibase_item"].to_s
    return true if item.match?(/\AQ\d+\z/) && taxon_names(item).any? { |taxon| taxa.include?(normalize(taxon)) }

    taxobox_names(summary["title"]).any? { |taxon| taxa.include?(normalize(taxon)) }
  end

  # The names under "Binomial name" or "Trinomial name" in the article's
  # taxobox, [] for none. A genus article's type species sits under "Type
  # species" and is not read.
  def taxobox_names(title)
    @taxoboxes.compute_if_absent(title.to_s) do
      html = @client.json(format(LEAD, ERB::Util.url_encode(title.to_s))).dig("parse", "text").to_s
      Nokogiri::HTML5.fragment(html).css("th").select { |th| th.text.squish.match?(/\A(?:bi|tri)nomial name\z/i) }
        .flat_map { |th| th.parent&.next_element&.css(".binomial, .trinomial").to_a || [] }
        .map { |taxon| taxon.dup.tap { |copy| copy.css("small, sup").each(&:remove) }.text.sub(/\(.*\z/m, "") }
    rescue WikimediaClient::NotFound
      []
    end
  end

  # The scientific names Wikidata records for an item (P225), [] for none.
  def taxon_names(item)
    @taxa.compute_if_absent(item) do
      claims = @client.json(format(TAXON_NAMES, item)).dig("claims", "P225") || []
      claims.filter_map { |claim| claim.dig("mainsnak", "datavalue", "value") }.grep(String)
    rescue WikimediaClient::NotFound
      []
    end
  end

  # A hybrid's "×" is written or left out ("Citrus × sinensis", "Citrus sinensis").
  def normalize(text)
    text.to_s.tr("_", " ").delete("×").squish.downcase
  end

  def image(summary)
    source = summary.dig("originalimage", "source") || summary.dig("thumbnail", "source")
    return NO_IMAGE unless source.to_s.match?(COMMONS_UPLOAD)

    @images.compute_if_absent(source) { commons_image(source) }
  end

  def commons_image(source)
    file = commons_file(source) or return NO_IMAGE
    info = @client.json(format(COMMONS, THUMB_WIDTH, ERB::Util.url_encode("File:#{file}")))
    details = info.dig("query", "pages", 0, "imageinfo", 0) or return NO_IMAGE
    meta = details["extmetadata"] || {}
    licence = meta.dig("LicenseShortName", "value").to_s.strip
    return NO_IMAGE unless SpeciesProfile.free_image_licence?(licence) && meta.dig("NonFree", "value").to_s != "true"

    bytes, type = begin
      @client.image(details["thumburl"].presence || details["url"])
    rescue WikimediaClient::TooLarge
      return NO_IMAGE # an animated GIF, say: the card is text only
    end
    return NO_IMAGE unless IMAGE_TYPES.include?(type)

    { image_page_url: details["descriptionurl"], image_author: author(meta), image_licence: licence,
      image_licence_url: meta.dig("LicenseUrl", "value").presence, image_content_type: type,
      image_width: details["thumbwidth"] || details["width"], image_height: details["thumbheight"] || details["height"],
      image_sha256: Digest::SHA256.hexdigest(bytes), image_data: bytes }
  end

  # "Name.jpg" from .../commons/a/ab/Name.jpg or .../commons/thumb/a/ab/Name.jpg/640px-Name.jpg.
  def commons_file(source)
    parts = URI(source).path.delete_prefix("/wikipedia/commons/").split("/")
    name = parts.first == "thumb" ? parts[3] : parts[2]
    name && URI.decode_uri_component(name)
  end

  # Commons gives the author as HTML; the card shows text and links the file page.
  def author(meta)
    html = meta.dig("Artist", "value").presence || meta.dig("Credit", "value")
    Nokogiri::HTML5.fragment(html.to_s).text.squish.truncate(200).presence
  end
end
