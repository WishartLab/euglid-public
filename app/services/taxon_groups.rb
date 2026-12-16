# Where a reference genome sits in NCBI's taxonomy, for deciding which
# annotation tools apply to it (config/variant_annotation_tools.yml,
# VariantAnnotationTools).
#
# A placement has one broad group and every taxon name the genome's lineage
# carries. Tools name either: `groups: [vertebrates]`, or `taxa: [Brassicales]`,
# which matches the name at any rank.
#
# The full lineage string (`taxonomic_lineage`, "cellular organisms, Eukaryota,
# Opisthokonta, Fungi, ...") decides when the genome has one. Otherwise the NCBI
# ranks do, read as HelixerLineage reads them:
#
#   Fungi                                          fungi
#   Chordata outside the tunicates and lancelets   vertebrates
#   other Metazoa                                  invertebrate_animals
#   Streptophyta outside the charophyte algae      land_plants
#   other Viridiplantae                            green_algae
#   no kingdom, a phylum (Apicomplexa, ...)        protists
#
# NCBI gives some reptiles (turtles) no class, so a chordate without one is a
# vertebrate. A row the old catalogue import shifted holds the kingdom in
# `phylum`; the group is read through that shift. A genome whose ranks cannot
# decide its group has none, with the reason, and then only the tools meant for
# every genome apply to it: an unknown lineage never qualifies for a tool meant
# for one group.
class TaxonGroups
  GROUPS = {
    "vertebrates" => "Vertebrates",
    "invertebrate_animals" => "Invertebrate animals",
    "land_plants" => "Land plants",
    "green_algae" => "Green algae",
    "fungi" => "Fungi",
    "protists" => "Protists and other algae"
  }.freeze

  KINGDOMS = %w[Metazoa Fungi Viridiplantae].freeze
  CHAROPHYTE_CLASSES = %w[Charophyceae Chlorokybophyceae Coleochaetophyceae Klebsormidiophyceae
                          Mesostigmatophyceae Zygnemophyceae Conjugatophyceae].freeze
  INVERTEBRATE_CHORDATE_CLASSES = %w[Ascidiacea Thaliacea Appendicularia Leptocardii].freeze
  RANKS = %i[kingdom phylum class_name order_name family genus].freeze

  # names: every taxon name in the lineage. outline: the few a reader needs to
  # see where it sits ("Chordata, Mammalia, Primates").
  Placement = Data.define(:group, :names, :outline, :taxon_id, :basis, :reason) do
    def label = GROUPS.fetch(group, "Unplaced")
    def placed? = group.present?
    def in_group?(key) = group == key
    def includes?(name) = names.include?(name)
  end

  def self.for(genome) = new(genome).placement

  def initialize(genome)
    @genome = genome
  end

  def placement
    lineage = @genome.taxonomic_lineage.to_s.split(",").map(&:strip).reject(&:empty?)
    lineage.any? ? from_lineage(lineage) : from_ranks
  end

  private

  def from_lineage(names)
    group =
      if names.include?("Fungi") then "fungi"
      elsif names.include?("Embryophyta") then "land_plants"
      elsif names.include?("Viridiplantae") then "green_algae"
      elsif names.include?("Vertebrata") then "vertebrates"
      elsif names.include?("Metazoa") then "invertebrate_animals"
      elsif names.include?("Eukaryota") then "protists"
      end
    reason = "#{subject}'s NCBI lineage (#{names.last(3).join(', ')}) is not a eukaryote one" unless group
    place(group, names + rank_names, names.last(3).join(", "), "NCBI lineage", reason)
  end

  def from_ranks
    kingdom, phylum, klass, order = %i[kingdom phylum class_name order_name].map { |rank| @genome.public_send(rank).presence }
    if KINGDOMS.include?(phylum)
      kingdom, phylum, klass, order = phylum, klass, order, @genome.family.presence
    end
    group, reason = group_from(kingdom, phylum, klass)
    clade = { "vertebrates" => "Vertebrata", "land_plants" => "Embryophyta" }[group]
    outline = [ (kingdom unless group), phylum, klass, order ].compact.join(", ")
    place(group, [ *rank_names, clade ].compact, outline, "NCBI ranks", reason)
  end

  def group_from(kingdom, phylum, klass)
    case kingdom
    when "Fungi" then "fungi"
    when "Metazoa"
      if phylum.nil? then [ nil, "#{subject}'s NCBI ranks name no phylum, so whether it is a vertebrate is not known" ]
      elsif phylum == "Chordata" && !INVERTEBRATE_CHORDATE_CLASSES.include?(klass) then "vertebrates"
      else "invertebrate_animals"
      end
    when "Viridiplantae"
      if phylum.nil? then [ nil, "#{subject}'s NCBI ranks name no phylum, so whether it is a land plant is not known" ]
      elsif phylum == "Streptophyta" && !CHAROPHYTE_CLASSES.include?(klass) then "land_plants"
      else "green_algae"
      end
    when nil
      phylum ? "protists" : [ nil, "#{subject}'s NCBI lineage is not recorded" ]
    else
      [ nil, "#{subject}'s NCBI kingdom #{kingdom} is not one EUGLID groups" ]
    end
  end

  def rank_names = RANKS.filter_map { |rank| @genome.public_send(rank).presence }

  def place(group, names, outline, basis, reason)
    Placement.new(group: group, names: names.uniq.freeze, outline: outline, taxon_id: @genome.organism_id,
                  basis: basis, reason: group ? nil : reason)
  end

  def subject
    @genome.species.presence || @genome.genome_name.presence || @genome.accession_number
  end
end
