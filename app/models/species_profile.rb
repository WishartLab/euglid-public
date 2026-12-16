# A catalogue species' card: the lead of its English Wikipedia article and, when
# that article's image is freely licensed on Wikimedia Commons, the image, with
# what attribution needs. Filled by `rake species:fetch_cards`
# (SpeciesCardFetcher) and shown by the taxonomy tree. EUGLID serves the text
# and the image itself, so a visitor's browser never contacts Wikimedia.
#
# `species` is the catalogue's own species string (genomes.species), which may
# name a strain ("Aspergillus fumigatus Af293"); `matched_name` is the name the
# article was found under ("Aspergillus fumigatus").
class SpeciesProfile < ApplicationRecord
  STATUSES = %w[found not_found failed].freeze

  # Wikipedia's text licence. The card names the article and links it, which
  # is where its authors are listed.
  TEXT_LICENCE = { name: "CC BY-SA 4.0", url: "https://creativecommons.org/licenses/by-sa/4.0/" }.freeze

  # Commons licence short names a card may show: public domain, CC0, and
  # Creative Commons Attribution with or without ShareAlike, any version or
  # port. Non-commercial, no-derivatives, GFDL-only and fair-use files are
  # left out.
  FREE_IMAGE_LICENCE = /\A(?:public domain|pd(?:[- ].*)?|cc0(?: 1\.0)?|cc[- ]by(?:-sa)? \d\.\d(?: [a-z]{2,})?)\z/i

  validates :species, presence: true, uniqueness: true
  validates :status, inclusion: { in: STATUSES }
  validates :fetched_at, presence: true

  scope :without_image_data, -> { select(column_names - [ "image_data" ]) }

  CARD_COLUMNS = %i[matched_name article_title article_url article_revision extract error
                    image_page_url image_author image_licence image_licence_url image_content_type
                    image_width image_height image_sha256 image_data].freeze

  # Save one fetch's outcome (SpeciesCardFetcher#call) as the species' card.
  # Every card column is rewritten, so a refreshed card never keeps a stale
  # image, except that a failed refresh of a found card keeps the card and only
  # records the error: a network failure must not take a card away.
  def self.record!(species, attributes)
    profile = find_or_initialize_by(species: species)
    if attributes[:status] == "failed" && profile.persisted? && profile.status == "found"
      profile.update!(error: attributes[:error])
    else
      profile.assign_attributes(CARD_COLUMNS.index_with(nil).merge(attributes).merge(fetched_at: Time.current))
      profile.save!
    end
    profile
  end

  def self.free_image_licence?(short_name)
    short_name.to_s.strip.match?(FREE_IMAGE_LICENCE)
  end

  def image?
    image_sha256.present?
  end

  # The search results' short form, by species: the lead cut to about two
  # lines, and the picture's URL and credit. One query for a page of results.
  SUMMARY_LENGTH = 240

  def self.summaries_for(species_names)
    names = species_names.compact_blank.uniq
    return {} if names.empty?

    without_image_data.where(species: names, status: "found").to_h { |profile| [ profile.species, profile.summary_json ] }
  end

  def summary_json
    card = card_json
    { extract: extract.to_s.truncate(SUMMARY_LENGTH, separator: " "),
      article: card[:article]&.slice(:title, :licence),
      image: card[:image]&.slice(:url, :author, :licence) }
  end

  # What the taxonomy tree's card shows. The image is served separately, at a
  # URL that changes with its bytes so it can be cached for good.
  def card_json
    {
      species: species, status: status, matched_name: matched_name,
      article: status == "found" ? {
        title: article_title, url: article_url, extract: extract,
        licence: TEXT_LICENCE[:name], licence_url: TEXT_LICENCE[:url]
      } : nil,
      image: image? ? {
        url: "/api/species_cards/#{id}/image?v=#{image_sha256.first(12)}",
        width: image_width, height: image_height, author: image_author,
        licence: image_licence, licence_url: image_licence_url, page_url: image_page_url
      } : nil
    }
  end
end
