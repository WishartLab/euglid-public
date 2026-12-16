require "rails_helper"

RSpec.describe SpeciesCardFetcher do
  # Canned Wikipedia and Commons replies, recording every URL asked for.
  class FakeWikimedia
    attr_reader :requested

    def initialize(summaries: {}, commons: {}, images: {}, taxa: {}, leads: {}, fail_with: nil)
      @summaries, @commons, @images, @taxa, @leads, @fail_with = summaries, commons, images, taxa, leads, fail_with
      @requested = []
    end

    def json(url)
      @requested << url
      raise @fail_with if @fail_with
      if url.start_with?("https://en.wikipedia.org/w/api.php")
        { "parse" => { "text" => @leads.fetch(CGI.unescape(url[/page=([^&]+)/, 1]), "") } }
      elsif url.start_with?("https://en.wikipedia.org/")
        title = CGI.unescape(url[%r{summary/([^?]+)}, 1]).tr("_", " ")
        @summaries.fetch(title) { raise WikimediaClient::NotFound, url }
      elsif url.start_with?("https://www.wikidata.org/")
        names = @taxa.fetch(url[/entity=(Q\d+)/, 1], [])
        { "claims" => { "P225" => names.map { |name| { "mainsnak" => { "datavalue" => { "value" => name } } } } } }
      else
        file = CGI.unescape(url[/titles=([^&]+)/, 1]).delete_prefix("File:")
        { "query" => { "pages" => [ { "imageinfo" => [ @commons.fetch(file) ] } ] } }
      end
    end

    def image(url)
      @requested << url
      image = @images.fetch(url)
      image.is_a?(Exception) ? raise(image) : image
    end
  end

  def summary(title, extract, image: nil)
    { "type" => "standard", "title" => title, "extract" => extract, "revision" => "123",
      "content_urls" => { "desktop" => { "page" => "https://en.wikipedia.org/wiki/#{title.tr(' ', '_')}" } },
      "originalimage" => image && { "source" => image } }.compact
  end

  def commons(licence, artist: "<a href='//commons.wikimedia.org/wiki/User:Ann'>Ann &amp; Bo</a>")
    { "thumburl" => "https://upload.wikimedia.org/thumb/480px-Yeast.jpg", "thumbwidth" => 480, "thumbheight" => 320,
      "descriptionurl" => "https://commons.wikimedia.org/wiki/File:Yeast.jpg",
      "extmetadata" => { "LicenseShortName" => { "value" => licence }, "Artist" => { "value" => artist },
                         "LicenseUrl" => { "value" => "https://creativecommons.org/licenses/by-sa/4.0" } } }
  end

  let(:yeast_image) { "https://upload.wikimedia.org/wikipedia/commons/thumb/a/ab/Yeast.jpg/1200px-Yeast.jpg" }
  let(:yeast) { summary("Saccharomyces cerevisiae", "Saccharomyces cerevisiae is a species of yeast.", image: yeast_image) }

  it "takes the article's lead and its freely licensed Commons image, with the credit" do
    client = FakeWikimedia.new(summaries: { "Saccharomyces cerevisiae" => yeast },
                               commons: { "Yeast.jpg" => commons("CC BY-SA 4.0") },
                               images: { "https://upload.wikimedia.org/thumb/480px-Yeast.jpg" => [ "JPEG", "image/jpeg" ] })
    card = described_class.new(client: client).call("Saccharomyces cerevisiae")

    expect(card).to include(status: "found", matched_name: "Saccharomyces cerevisiae", article_revision: 123,
                            extract: "Saccharomyces cerevisiae is a species of yeast.",
                            article_url: "https://en.wikipedia.org/wiki/Saccharomyces_cerevisiae",
                            image_licence: "CC BY-SA 4.0", image_author: "Ann & Bo", image_width: 480,
                            image_content_type: "image/jpeg", image_data: "JPEG",
                            image_sha256: Digest::SHA256.hexdigest("JPEG"),
                            image_page_url: "https://commons.wikimedia.org/wiki/File:Yeast.jpg")
  end

  it "reads a Commons image from either Wikimedia host" do
    on_thumb_host = yeast.merge("originalimage" => { "source" =>
      "https://thumb.wikimedia.org/wikipedia/commons/thumb/a/ab/Yeast.jpg/3840px-Yeast.jpg?utm_source=en.wikipedia.org" })
    client = FakeWikimedia.new(summaries: { "Saccharomyces cerevisiae" => on_thumb_host },
                               commons: { "Yeast.jpg" => commons("CC0") },
                               images: { "https://upload.wikimedia.org/thumb/480px-Yeast.jpg" => [ "JPEG", "image/jpeg" ] })

    expect(described_class.new(client: client).call("Saccharomyces cerevisiae")).to include(image_licence: "CC0", image_data: "JPEG")
  end

  it "looks a strain up under its species, and fetches a species shared by strains once" do
    client = FakeWikimedia.new(summaries: { "Saccharomyces cerevisiae" => yeast.except("originalimage") })
    fetcher = described_class.new(client: client)

    expect(fetcher.call("Saccharomyces cerevisiae S288C")).to include(status: "found", matched_name: "Saccharomyces cerevisiae")
    expect(fetcher.call("Saccharomyces cerevisiae YJM789")).to include(status: "found", image_sha256: nil)
    expect(client.requested.count { |url| url.include?("Saccharomyces_cerevisiae") }).to eq(1)
  end

  it "does not take a genus article reached by redirect for the species" do
    genus = summary("Kwoniella", "Kwoniella is a genus of fungi in the family Cryptococcaceae.").merge("wikibase_item" => "Q1")
    client = FakeWikimedia.new(summaries: { "Kwoniella botswanensis" => genus }, taxa: { "Q1" => [ "Kwoniella" ] })

    expect(described_class.new(client: client).call("Kwoniella botswanensis")).to eq(status: "not_found", error: nil)
  end

  it "takes an article under its common name when Wikidata says it is the species" do
    # The summary resolves the redirect and drops "(Zea mays)" from the text.
    maize = summary("Maize", "Maize, also known as corn, is a tall stout grass.").merge("wikibase_item" => "Q11575")
    client = FakeWikimedia.new(summaries: { "Zea mays" => maize }, taxa: { "Q11575" => [ "Zea mays" ] })

    expect(described_class.new(client: client).call("Zea mays")).to include(status: "found", article_title: "Maize")
    expect(described_class.new(client: FakeWikimedia.new(summaries: { "Zea mays" => maize }, taxa: {})).call("Zea mays"))
      .to include(status: "not_found")
  end

  # A taxobox as Wikipedia renders it: the name in italics, the author after it.
  def taxobox(heading, name, css: "binomial")
    <<~HTML
      <table class="infobox biota"><tbody>
        <tr><th colspan="2"><a href="/wiki/Binomial_nomenclature">#{heading}</a></th></tr>
        <tr><td colspan="2"><b><span class="#{css}"><span></span><i>#{name}</i></span></b><br /><small>Linnaeus, 1758</small></td></tr>
      </tbody></table>
    HTML
  end

  it "takes an article whose taxobox gives the species as its binomial name" do
    # "Cattle" sits on Wikidata's item for the animal, which has no taxon name,
    # and the summary drops "(Bos taurus)" from the text.
    cattle = summary("Cattle", "Cattle are large, domesticated, bovid ungulates.").merge("wikibase_item" => "Q830")
    client = FakeWikimedia.new(summaries: { "Bos taurus" => cattle }, leads: { "Cattle" => taxobox("Binomial name", "Bos taurus") })

    expect(described_class.new(client: client).call("Bos taurus")).to include(status: "found", article_title: "Cattle")
  end

  it "does not take a genus article for its type species, or an article for a related species" do
    genus = summary("Kwoniella", "Kwoniella is a genus of fungi.")
    client = FakeWikimedia.new(summaries: { "Kwoniella botswanensis" => genus },
                               leads: { "Kwoniella" => taxobox("Type species", "Kwoniella botswanensis") })
    expect(described_class.new(client: client).call("Kwoniella botswanensis")).to include(status: "not_found")

    potato = summary("Potato", "The potato is a starchy tuberous vegetable.")
    client = FakeWikimedia.new(summaries: { "Solanum stenotomum" => potato },
                               leads: { "Potato" => taxobox("Binomial name", "Solanum tuberosum") })
    expect(described_class.new(client: client).call("Solanum stenotomum")).to include(status: "not_found")
  end

  it "finds a renamed species through the names NCBI files it under" do
    # Wikipedia still has the article under the old name, and has no page for the new one.
    candida = summary("Candida auris", "Candida auris is a species of fungus.").merge("wikibase_item" => "Q2")
    client = FakeWikimedia.new(summaries: { "Candida auris" => candida }, taxa: { "Q2" => [ "Candida auris" ] })
    fetcher = described_class.new(client: client)

    expect(fetcher.call("Candidozyma auris", synonyms: [ "Candida auris", "Candida sp. KM-143", "yeast" ]))
      .to include(status: "found", matched_name: "Candida auris", article_title: "Candida auris")
    expect(fetcher.call("Candidozyma auris")).to include(status: "not_found")
  end

  it "reads a synonym's taxobox name, with or without its authority, and a trinomial" do
    rugulosum = summary("Penicillium rugulosum", "Penicillium rugulosum is a fungus.")
    horse = summary("Horse", "The horse is a domesticated, one-toed, hoofed mammal.")
    client = FakeWikimedia.new(summaries: { "Talaromyces rugulosus" => rugulosum, "Equus caballus" => horse },
                               leads: { "Penicillium rugulosum" => taxobox("Binomial name", "Penicillium rugulosum"),
                                        "Horse" => taxobox("Trinomial name", "Equus ferus caballus", css: "trinomial") })
    fetcher = described_class.new(client: client)

    expect(fetcher.call("Talaromyces rugulosus", synonyms: [ "Penicillium rugulosum Thom 1910" ])).to include(status: "found")
    expect(fetcher.call("Equus caballus", synonyms: [ "Equus ferus caballus", "horse" ])).to include(status: "found", article_title: "Horse")
  end

  it "does not match a synonym against a title, or a related species' article" do
    # NCBI's list holds common names too: "American bullfrog" names no taxon.
    bullfrog = summary("American bullfrog", "The American bullfrog is a large frog.")
    client = FakeWikimedia.new(summaries: { "American bullfrog" => bullfrog })
    expect(described_class.new(client: client).call("Aquarana catesbeiana", synonyms: [ "American bullfrog" ]))
      .to include(status: "not_found")

    # The "M form" is not Anopheles gambiae, whose article the name redirects to.
    gambiae = summary("Anopheles gambiae", "Anopheles gambiae is a species complex of mosquito.")
    client = FakeWikimedia.new(summaries: { "Anopheles coluzzii" => gambiae, "Anopheles gambiae" => gambiae },
                               leads: { "Anopheles gambiae" => taxobox("Binomial name", "Anopheles gambiae") })
    expect(described_class.new(client: client).call("Anopheles coluzzii", synonyms: [ "Anopheles gambiae M" ]))
      .to include(status: "not_found")
  end

  it "reads the scientific name in NCBI's names, without an authority" do
    expect(described_class.scientific_name("Lithobates catesbeianus (Shaw, 1802)")).to eq("Lithobates catesbeianus")
    expect(described_class.scientific_name("Penicillium rugulosum Thom 1910")).to eq("Penicillium rugulosum")
    expect(described_class.scientific_name("Equus ferus caballus")).to eq("Equus ferus caballus")
    expect(described_class.scientific_name("Anopheles gambiae M")).to be_nil
    expect(described_class.scientific_name("Candida sp. KM-143")).to be_nil
    expect(described_class.scientific_name("horse")).to be_nil
  end

  it "matches a hybrid's name with or without its multiplication sign" do
    orange = summary("Citrus × sinensis", "The orange is the fruit of various citrus species.")
    client = FakeWikimedia.new(summaries: { "Citrus sinensis" => orange })

    expect(described_class.new(client: client).call("Citrus sinensis")).to include(status: "found", article_title: "Citrus × sinensis")
  end

  it "keeps the text but no picture when the image is too large to store" do
    too_large = WikimediaClient::TooLarge.new("an animated GIF")
    client = FakeWikimedia.new(summaries: { "Saccharomyces cerevisiae" => yeast },
                               commons: { "Yeast.jpg" => commons("CC BY-SA 4.0") },
                               images: { "https://upload.wikimedia.org/thumb/480px-Yeast.jpg" => too_large })

    expect(described_class.new(client: client).call("Saccharomyces cerevisiae"))
      .to include(status: "found", image_data: nil, image_licence: nil)
  end

  it "keeps the text but no picture when the image is not free or not on Commons" do
    images = { "Yeast.jpg" => commons("CC BY-NC 2.0") }
    expect(described_class.new(client: FakeWikimedia.new(summaries: { "Saccharomyces cerevisiae" => yeast }, commons: images))
      .call("Saccharomyces cerevisiae")).to include(status: "found", image_data: nil, image_licence: nil)

    local = summary("Saccharomyces cerevisiae", "Saccharomyces cerevisiae is a yeast.",
                    image: "https://upload.wikimedia.org/wikipedia/en/a/ab/Fair_use.jpg")
    client = FakeWikimedia.new(summaries: { "Saccharomyces cerevisiae" => local })
    expect(described_class.new(client: client).call("Saccharomyces cerevisiae")).to include(status: "found", image_data: nil)
    expect(client.requested.none? { |url| url.include?("commons.wikimedia.org") }).to be(true)
  end

  it "reports a network failure as failed rather than raising" do
    client = FakeWikimedia.new(fail_with: WikimediaClient::Error.new("answered HTTP 502"))

    expect(described_class.new(client: client).call("Saccharomyces cerevisiae"))
      .to eq(status: "failed", error: "WikimediaClient::Error: answered HTTP 502")
  end

  it "reads infraspecific names and drops remarks" do
    expect(described_class.candidates("Daucus carota subsp. sativus")).to eq([ "Daucus carota subsp. sativus", "Daucus carota" ])
    expect(described_class.candidates("Plasmodium adleri (nom. inval.)")).to eq([ "Plasmodium adleri" ])
    expect(described_class.candidates("Leishmania braziliensis MHOM/BR/75/M2904")).to eq([ "Leishmania braziliensis" ])
    expect(described_class.candidates("Homo")).to eq([])
  end
end
