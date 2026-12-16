require "json"
require "net/http"

# Classifications and names from NCBI Datasets v2 taxonomy reports, fetched in
# batches of taxon ids. genomes:repair_taxonomy uses the classifications to
# rewrite genome rows whose ranks were left blank or shifted; GenomeOtherNames
# uses the names so search finds a genome by any name NCBI knows it by.
class NcbiTaxonomy
  ENDPOINT = "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/%s/dataset_report".freeze
  NAMES_ENDPOINT = "https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/%s/name_report".freeze
  BATCH_SIZE = 100
  RANKS = %w[kingdom phylum class order family genus species].freeze

  class Error < StandardError; end

  # { tax_id => { "kingdom" => "Metazoa", ..., "species" => "Osmia bicornis" } }
  # for every taxon NCBI recognises. A rank NCBI does not assign is absent:
  # most protist lineages have no kingdom. Unrecognised ids are left out.
  def self.classifications(tax_ids, api_key: ENV["NCBI_API_KEY"])
    api_key = nil if api_key.blank? || api_key == "your_ncbi_api_key"

    tax_ids.compact.uniq.each_slice(BATCH_SIZE).each_with_object({}) do |batch, found|
      fetch_reports(batch, api_key).each do |report|
        taxonomy = report["taxonomy"] or next
        ranks = (taxonomy["classification"] || {}).slice(*RANKS)
                                                  .transform_values { |node| node["name"].presence }
                                                  .compact
        found[taxonomy["tax_id"].to_i] = ranks
      end
    end
  end

  # { tax_id => ["Lathyrus oleraceus", "Pisum sativum", ..., "garden pea", "pea", "peas"] }:
  # the current scientific name, its synonyms, basionym and informal names, and
  # the curator's and other common names, for every taxon NCBI recognises.
  #
  # A taxon below species (a strain, subspecies, variety or isolate) also gets
  # its species' names, which is where NCBI keeps them: yeast R64 is filed under
  # the strain S288C (559292), which has no common name, while its species
  # (4932) is "brewer's yeast" and "baker's yeast".
  def self.names(tax_ids, api_key: ENV["NCBI_API_KEY"])
    api_key = nil if api_key.blank? || api_key == "your_ncbi_api_key"

    taxa = name_reports(tax_ids, api_key)
    below_species = taxa.select { |_, taxonomy| taxonomy["rank"].present? && taxonomy["rank"] != "SPECIES" }.keys
    species_of = species_ids(below_species, api_key)
    species = taxa.slice(*species_of.values).merge(name_reports(species_of.values - taxa.keys, api_key))

    taxa.to_h do |tax_id, taxonomy|
      names = names_in(taxonomy)
      names += names_in(species[species_of[tax_id]]) if species_of[tax_id]
      [ tax_id, names.uniq ]
    end
  end

  # { tax_id => taxonomy } from the name report.
  def self.name_reports(tax_ids, api_key)
    tax_ids.compact.uniq.each_slice(BATCH_SIZE).each_with_object({}) do |batch, found|
      fetch_reports(batch, api_key, NAMES_ENDPOINT).each do |report|
        taxonomy = report["taxonomy"] or next
        found[taxonomy["tax_id"].to_i] = taxonomy
      end
    end
  end
  private_class_method :name_reports

  # { tax_id => its species' tax_id } for taxa filed below species.
  def self.species_ids(tax_ids, api_key)
    tax_ids.compact.uniq.each_slice(BATCH_SIZE).each_with_object({}) do |batch, found|
      fetch_reports(batch, api_key).each do |report|
        taxonomy = report["taxonomy"] or next
        species = taxonomy.dig("classification", "species", "id").to_i
        found[taxonomy["tax_id"].to_i] = species if species.positive? && species != taxonomy["tax_id"].to_i
      end
    end
  end
  private_class_method :species_ids

  def self.names_in(taxonomy)
    return [] unless taxonomy

    current = taxonomy["current_scientific_name"] || {}
    [
      current["name"],
      *Array(current["homotypic_synonyms"]).map { |synonym| synonym["name"] },
      *Array(current["heterotypic_synonyms"]).map { |synonym| synonym["name"] },
      current.dig("basionym", "name"),
      *Array(current["informal_names"]),
      taxonomy["curator_common_name"],
      *Array(taxonomy["other_common_names"])
    ].grep(String).map(&:strip).reject(&:empty?)
  end
  private_class_method :names_in

  def self.fetch_reports(tax_ids, api_key, endpoint = ENDPOINT)
    uri = URI(format(endpoint, tax_ids.join(",")))
    request = Net::HTTP::Get.new(uri)
    request["api-key"] = api_key if api_key
    response = Net::HTTP.start(uri.host, uri.port, use_ssl: true, open_timeout: 15, read_timeout: 60) do |http|
      http.request(request)
    end
    raise Error, "NCBI taxonomy returned HTTP #{response.code} for #{tax_ids.size} taxa" unless response.is_a?(Net::HTTPSuccess)

    JSON.parse(response.body).fetch("reports", [])
  end
  private_class_method :fetch_reports
end
