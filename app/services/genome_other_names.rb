# Keeps genomes.other_names, the names NCBI knows a genome's organism by that
# its own columns do not hold: synonyms such as Pisum sativum for garden pea
# (now Lathyrus oleraceus), basionyms, informal names and other common names.
# GenomeSearch matches them through the generated genomes.search_text.
#
#   GenomeOtherNames.new(Genome.not_suppressed.to_a).changes  # => [[genome, "Pisum sativum\npea\n..."], ...]
class GenomeOtherNames
  def initialize(genomes, fetch: NcbiTaxonomy.method(:names))
    @genomes = genomes.select(&:organism_id)
    @fetch = fetch
  end

  # [genome, new other_names] for each genome whose value would change. A taxon
  # NCBI does not return is left alone rather than cleared.
  def changes
    names = @fetch.call(@genomes.map(&:organism_id))
    @genomes.filter_map do |genome|
      next unless names.key?(genome.organism_id)

      value = self.class.other_names_for(genome, names[genome.organism_id])
      [ genome, value ] unless value == genome.other_names
    end
  end

  def self.apply!(genome, value)
    genome.update_column(:other_names, value)
  end

  # NCBI's names less those the genome row already shows, one per line.
  def self.other_names_for(genome, names)
    shown = [ genome.species, genome.genome_name, genome.common_name ].compact.map(&:downcase)
    Array(names).uniq(&:downcase).reject { |name| shown.include?(name.downcase) }.join("\n").presence
  end
end
