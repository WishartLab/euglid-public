# How much of a genome's protein-coding gene set the gene-record pass gave
# function to, from the stats the pass records in `genomes.annotation_sources`
# (bioservice services/gene_records.py). One formula for the refresh's log line
# and for the genome page (GET /api/genome).
class AnnotationCoverage
  # The join steps that attach a UniProt entry to a gene, in the pass's order.
  UNIPROT_STEPS = %w[refseq sequence gene_protein ncbi_link gene_id].freeze
  # Where a gene's GO terms came from, in order of precedence.
  GO_SOURCES = %w[uniprot ncbi interpro].freeze
  # Share of coding genes UniProt's RefSeq/GeneID-linked entries must reach for
  # the pass to join on identifiers alone (LINKED_SHARE in
  # bioservice/tools/UniProtService.py).
  LINKED_SHARE = 0.6

  # nil for a genome the gene-record pass has not reached.
  def self.for(genome)
    recorded = genome.annotation_sources
    return nil if genome.annotation_refreshed_at.nil? || !recorded.is_a?(Hash) || recorded["stats"].blank?

    new(recorded["stats"], recorded["sources"] || {}, refreshed_at: genome.annotation_refreshed_at)
  end

  attr_reader :stats, :sources, :refreshed_at

  def initialize(stats, sources = {}, refreshed_at: nil)
    @stats = stats || {}
    @sources = sources || {}
    @refreshed_at = refreshed_at
  end

  def coding = stats["coding"].to_i
  def uniprot = UNIPROT_STEPS.sum { |step| stats["uniprot_#{step}"].to_i }
  def reviewed = stats["uniprot_reviewed"].to_i
  def interpro = stats["interpro_matched"].to_i
  def go = GO_SOURCES.sum { |source| stats["go_#{source}"].to_i }

  # Why UniProt reaches the genes it does, as the three groups of review plan B7:
  #   "identifiers" - entries linked to RefSeq or GeneID cover most coding genes;
  #   "sequence"    - UniProt holds entries for most genes, but from another gene
  #                   set, so they are matched by protein sequence;
  #   "sparse"      - UniProt holds fewer entries than 60% of the coding genes.
  # nil when the pass did not record UniProt's counts.
  def uniprot_route
    return nil if coding.zero? || sources["uniprot_total"].nil?
    return "identifiers" if sources["uniprot_linked"].to_i >= LINKED_SHARE * coding
    return "sequence" if sources["uniprot_total"].to_i >= LINKED_SHARE * coding

    "sparse"
  end

  def as_json(*)
    {
      "refreshed_at" => refreshed_at&.iso8601,
      "coding_genes" => coding,
      "uniprot" => uniprot,
      "uniprot_reviewed" => reviewed,
      "interpro" => interpro,
      "go" => go,
      "go_by_source" => GO_SOURCES.index_with { |source| stats["go_#{source}"].to_i },
      "uniprot_route" => uniprot_route,
      "uniprot_entries" => sources["uniprot_total"],
      "uniprot_release" => sources["uniprot_release"]
    }
  end

  # "UniProt 97.5% (18853 reviewed) · InterPro 97.5% · GO 95.9% of 19898 coding genes"
  def line
    return "no protein-coding genes" unless coding.positive?

    "UniProt #{self.class.share(uniprot, coding)} (#{reviewed} reviewed) · " \
      "InterPro #{self.class.share(interpro, coding)} · " \
      "GO #{self.class.share(go, coding)} of #{coding} coding genes"
  end

  def self.share(count, total)
    total.to_i.positive? ? format("%.1f%%", 100.0 * count.to_i / total) : "-"
  end
end
