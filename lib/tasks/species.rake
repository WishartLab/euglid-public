# Species cards for the taxonomy tree (SpeciesProfile, SpeciesCardFetcher):
# English Wikipedia's lead for each catalogue species and, when the article's
# image is freely licensed on Wikimedia Commons, a 480 px copy with its credit.
namespace :species do
  desc "Fetch species cards from Wikipedia and Wikimedia Commons. " \
       "Species without a card and failed ones by default; SPECIES=name, REFRESH=1 (all), LIMIT=n, WORKERS=4"
  task fetch_cards: :environment do
    live = Genome.not_suppressed.where.not(species: [ nil, "" ])
    names = if ENV["SPECIES"].present?
      [ ENV["SPECIES"].strip ]
    else
      live.distinct.order(:species).pluck(:species)
    end
    unless ENV["REFRESH"] == "1" || ENV["SPECIES"].present?
      settled = SpeciesProfile.where(status: %w[found not_found]).pluck(:species).to_set
      names = names.reject { |name| settled.include?(name) }
    end
    names = names.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].to_i.positive?
    workers = (ENV["WORKERS"].presence || 4).to_i.clamp(1, 8)

    # The other names NCBI files each species under (genomes:refresh_other_names),
    # through which a renamed species finds its article.
    synonyms = live.where(species: names).where.not(other_names: [ nil, "" ]).pluck(:species, :other_names)
                   .each_with_object(Hash.new { |hash, key| hash[key] = [] }) do |(species, other_names), found|
                     found[species] |= other_names.lines.map(&:strip).reject(&:empty?)
                   end

    puts "Fetching #{names.size} species cards on #{workers} workers"
    started = Time.current
    tally = SpeciesCardFetcher.run(names, synonyms: synonyms, workers: workers, report: ->(line) { puts line })
    puts "Done in #{(Time.current - started).round} s: " +
         %w[found_with_image found_text_only not_found failed].map { |key| "#{tally[key]} #{key.tr('_', ' ')}" }.join(", ")
    abort "#{tally['failed']} failed; run the task again to retry them" if tally["failed"].positive?
  end
end
