require "digest"

# A catalogue tree, not an inferred phylogeny. Read only the small metadata
# columns needed by the picker; never load sequence or CGView JSON columns.
class GenomeTaxonomyTree
  RANKS = {
    kingdom: :kingdom, phylum: :phylum, class: :class_name,
    order: :order_name, family: :family, genus: :genus, species: :species
  }.freeze
  FIELDS = (RANKS.values + %i[accession_number genome_name common_name status protein_count busco_score]).freeze
  # Genomes NCBI gives no kingdom. Animals, plants and fungi all have one, so
  # these are protist lineages: in November 2026, 45 genomes in Apicomplexa,
  # Euglenozoa, Bacillariophyta, Fornicata, Evosea, Oomycota, Parabasalia and
  # Rhodophyta. `genomes:repair_taxonomy` restores a kingdom lost to bad
  # metadata, which would otherwise land a genome here. The browse list
  # (Api::GenomesController) uses the same name.
  PROTISTS = "Protists".freeze
  UNCLASSIFIED = "Unclassified".freeze
  GROUP_DESCRIPTIONS = {
    PROTISTS => "Eukaryotes that are not animals, plants or fungi. NCBI gives them no kingdom, " \
                "so they are grouped here for browsing; they are not a single evolutionary clade.",
    UNCLASSIFIED => "References whose catalogue record carries no taxonomy, grouped here for browsing."
  }.freeze

  def self.call
    new.call
  end

  def call
    root = branch("root", "Eukaryotes", "catalogue")
    Genome.not_suppressed.order(:accession_number).pluck(*FIELDS).each do |values|
      record = FIELDS.zip(values).to_h
      lineage = RANKS.filter_map { |rank, column| [ rank.to_s, record[column] ] if record[column].present? }
      if record[:kingdom].blank?
        lineage.unshift([ "group", lineage.empty? ? UNCLASSIFIED : PROTISTS ])
      end

      node = root
      count(node, record)
      path = []
      lineage.each do |rank, name|
        path << [ rank, name ]
        key = [ rank, name ]
        node = node[:children][key] ||= branch("taxon-#{Digest::SHA256.hexdigest(path.to_json)[0, 20]}", name, rank,
                                               rank == "group" ? GROUP_DESCRIPTIONS[name] : nil)
        count(node, record)
      end
      accession = record[:accession_number]
      name = record[:common_name].presence || record[:genome_name].presence || record[:species].presence || accession
      node[:children][[ "assembly", accession ]] = {
        id: "genome-#{accession}", name: name,
        rank: "assembly", count: 1, built_count: record[:status] == "complete" ? 1 : 0,
        genome: {
          accession_number: accession,
          genome_name: name,
          scientific_name: record[:species].presence || record[:genome_name].presence,
          # The catalogue species name a species card is kept under (SpeciesProfile).
          species: record[:species].presence,
          common_name: record[:common_name], status: record[:status],
          protein_count: record[:protein_count], busco_score: record[:busco_score],
          taxonomy_display: RANKS.values.filter_map { |column| record[column].presence }.join(" › ")
        }
      }
    end
    finalize(root)
  end

  private

  def branch(id, name, rank, description = nil)
    { id: id, name: name, rank: rank, description: description, count: 0, built_count: 0, children: {} }.compact
  end

  def count(node, record)
    node[:count] += 1
    node[:built_count] += 1 if record[:status] == "complete"
  end

  def finalize(node)
    if node[:children]
      node[:children] = node[:children].values.sort_by { |child| [ child[:rank] == "group" ? 1 : 0, child[:name].to_s.downcase, child[:id] ] }
      node[:children].each { |child| finalize(child) }
    end
    node
  end
end
