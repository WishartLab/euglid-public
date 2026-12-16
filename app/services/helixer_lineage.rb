# The Helixer lineage model for a FASTA submission, from its selected
# reference's NCBI lineage (docs/FASTA_PIPELINE.md, "Helixer gene prediction"):
#
#   Fungi                 fungi
#   Embryophyta           land_plant
#   Vertebrata            vertebrate
#   other Metazoa         invertebrate
#
# Anything else (protists such as Plasmodium, algae) has no model, and the
# prediction is recorded as unavailable with the reason.
#
# The full lineage string (`taxonomic_lineage`, "cellular organisms, Eukaryota,
# Opisthokonta, Fungi, ...") decides when the genome has one. Otherwise the NCBI
# ranks do, read as the completeness lineage is (bioservice
# services/assembly_completeness.py): a kingdom name may sit in `phylum` on rows
# the old catalogue import shifted, and land plants are the Streptophyta outside
# the charophyte classes. Every chordate class outside the tunicates and
# lancelets is a vertebrate one; NCBI gives reptiles such as turtles no class at
# all, so a chordate without a class is a vertebrate too.
class HelixerLineage
  Choice = Data.define(:model, :basis, :reason) do
    def supported? = model.present?
  end

  MODELS = %w[fungi land_plant vertebrate invertebrate].freeze
  CHAROPHYTE_CLASSES = %w[Charophyceae Chlorokybophyceae Coleochaetophyceae Klebsormidiophyceae
                          Mesostigmatophyceae Zygnemophyceae Conjugatophyceae].freeze
  INVERTEBRATE_CHORDATE_CLASSES = %w[Ascidiacea Thaliacea Appendicularia Leptocardii].freeze
  COVERS = "Helixer has models for fungi, land plants, vertebrates and other animals only".freeze

  def self.for(genome) = new(genome).choice

  def initialize(genome)
    @genome = genome
  end

  def choice
    return none("No reference genome is recorded for this submission") unless @genome

    names = @genome.taxonomic_lineage.to_s.split(",").map(&:strip).reject(&:empty?)
    names.any? ? from_lineage(names) : from_ranks
  end

  private

  def from_lineage(names)
    return supported("fungi", "Fungi") if names.include?("Fungi")
    return supported("land_plant", "Embryophyta") if names.include?("Embryophyta")
    return supported("vertebrate", "Vertebrata") if names.include?("Vertebrata")
    return supported("invertebrate", "Metazoa, not Vertebrata") if names.include?("Metazoa")

    none("#{COVERS}; #{subject} is in #{names.last(3).join(', ')}")
  end

  KINGDOMS = %w[Metazoa Fungi Viridiplantae].freeze

  def from_ranks
    kingdom, phylum, klass = @genome.kingdom.presence, @genome.phylum.presence, @genome.class_name.presence
    # A row the old catalogue import shifted holds the kingdom in `phylum`, the
    # phylum in `class_name` and the class in `order_name`.
    if KINGDOMS.include?(phylum)
      kingdom, phylum, klass = phylum, klass, @genome.order_name.presence
    end
    if kingdom == "Fungi"
      supported("fungi", "Fungi", ranks: true)
    elsif kingdom == "Metazoa" && phylum == "Chordata" && !INVERTEBRATE_CHORDATE_CLASSES.include?(klass)
      supported("vertebrate", "Chordata#{klass ? " (#{klass})" : ''}, not a tunicate or lancelet", ranks: true)
    elsif kingdom == "Metazoa" && phylum.nil?
      none("The reference's NCBI ranks name no phylum, so whether it is a vertebrate is not known")
    elsif kingdom == "Metazoa"
      supported("invertebrate", "Metazoa (#{[ phylum, klass ].compact.join(', ')}), not Vertebrata", ranks: true)
    elsif kingdom == "Viridiplantae" && phylum == "Streptophyta" && !CHAROPHYTE_CLASSES.include?(klass)
      supported("land_plant", "Streptophyta outside the charophyte algae", ranks: true)
    elsif [ kingdom, phylum, klass ].none?
      none("The reference's NCBI lineage is not recorded, so no Helixer model can be chosen")
    else
      none("#{COVERS}; #{subject} is in #{[ kingdom, phylum, klass ].compact.join(', ')}")
    end
  end

  def supported(model, taxon, ranks: false)
    Choice.new(model: model, reason: nil,
               basis: "#{subject} is in #{taxon}, by its NCBI #{ranks ? 'ranks' : 'lineage'}")
  end

  def none(reason) = Choice.new(model: nil, basis: nil, reason: reason)

  def subject
    @genome.species.presence || @genome.accession_number
  end
end
