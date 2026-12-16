# Rewrites a genome's taxonomy ranks from NCBI's classification of its taxon
# (`organism_id`). Two kinds of row need it:
#
#   * builds whose NCBI taxonomy lookup failed. The bioservice then returns no
#     ranks, and PipelineResultPersister writes only ranks that are present, so
#     every rank stays blank;
#   * rows seeded from the old app's catalogue CSV, which split on the comma in
#     a common name such as "wasps, ants & bees" and moved each rank one column
#     along, so "Metazoa" sits in `phylum` and the genus in `species`.
#
# Both show up as a blank kingdom or a kingdom name in `phylum`. Protists also
# have a blank kingdom, because NCBI gives most protist lineages none; they
# come back from NCBI as they are and are left unchanged.
class GenomeTaxonomyRepair
  KINGDOMS = %w[Metazoa Viridiplantae Fungi].freeze
  COLUMNS = {
    "kingdom" => :kingdom, "phylum" => :phylum, "class" => :class_name,
    "order" => :order_name, "family" => :family, "genus" => :genus
  }.freeze

  # `before` and `after` map each column to its value; only differing columns
  # are written.
  Change = Struct.new(:genome, :before, :after) do
    def columns
      after.select { |column, value| before[column] != value }
    end
  end

  def self.candidates(scope = Genome.not_suppressed)
    scope.where.not(organism_id: nil)
         .where("COALESCE(kingdom, '') = '' OR phylum IN (?)", KINGDOMS)
  end

  def initialize(genomes, fetch: NcbiTaxonomy.method(:classifications))
    @genomes = genomes.to_a
    @fetch = fetch
  end

  # [changes, unknown]: a Change for every genome whose ranks differ from
  # NCBI's, and the genomes whose taxon NCBI does not recognise.
  def plan
    found = @fetch.call(@genomes.filter_map(&:organism_id))
    changes = []
    unknown = []

    @genomes.each do |genome|
      ranks = found[genome.organism_id]
      next unknown << genome unless ranks

      after = COLUMNS.to_h { |rank, column| [ column, ranks[rank] ] }
      # A species with no space is blank or a genus left there by the shift;
      # a binomial or subspecies name is kept.
      after[:species] = ranks["species"] if ranks["species"] && !genome.species.to_s.strip.include?(" ")
      before = after.keys.to_h { |column| [ column, genome[column].presence ] }
      changes << Change.new(genome, before, after) unless before == after
    end

    [ changes, unknown ]
  end

  def self.apply!(change)
    change.genome.update_columns(change.columns.merge(updated_at: Time.current))
  end
end
