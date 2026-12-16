# Species cards for the taxonomy tree. Public, like the rest of the genome
# catalogue; the card's image is served from here, so a visitor's browser never
# contacts Wikimedia (see SECURITY.md, "Cookies, browser storage and
# third-party requests").
class Api::SpeciesCardsController < Api::BaseController
  IMAGE_TYPES = SpeciesCardFetcher::IMAGE_TYPES

  # GET /api/species_cards?species=Saccharomyces%20cerevisiae
  #
  # A species without a card answers 200 with `null`, not 404: having no card is
  # an ordinary answer, and browsers print every 404 to the console, so the
  # most-visited genome page (human, which has none) logged an error per visit.
  def show
    species = params[:species].to_s.strip
    return render_error("species is required") if species.blank?

    profile = SpeciesProfile.without_image_data.find_by(species: species, status: "found")
    expires_in 1.hour, public: true
    render json: profile&.card_json
  end

  # GET /api/species_cards/:id/image?v=<sha256 prefix>. The URL changes with the
  # image, so it can be cached for good.
  def image
    profile = SpeciesProfile.select(:id, :image_data, :image_content_type, :image_sha256).find_by(id: params[:id])
    unless profile&.image? && IMAGE_TYPES.include?(profile.image_content_type)
      return head :not_found
    end

    expires_in 1.year, public: true
    response.headers["X-Content-Type-Options"] = "nosniff"
    send_data profile.image_data, type: profile.image_content_type, disposition: "inline"
  end
end
