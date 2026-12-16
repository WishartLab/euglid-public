# The loaded ClinGen specifications by gene, for AcmgEvidenceRunAnnotator: read
# once per run (a few hundred rows), merged where a gene has more than one
# (ClingenSpecification.merge), and looked up per allele by its gene symbol.
class ClingenSpecificationIndex
  def self.load
    rows = ReferenceEvidenceRecord.where(source: ClingenSpecification::SOURCE).pluck(:gene_symbol, :payload)
    new(rows.group_by(&:first).transform_values { |pairs| ClingenSpecification.merge(pairs.map(&:last)) })
  end

  def initialize(by_gene)
    @by_gene = by_gene
  end

  def size = @by_gene.size
  def empty? = @by_gene.empty?

  # The specification for an allele's gene, or nil. A symbol ANNOVAR joined from
  # two gene models ("A;B") takes one only when exactly one of them has a panel.
  def for(gene_symbol)
    found = gene_symbol.to_s.split(/[;,]/).map { |symbol| symbol.strip.upcase }.uniq.filter_map { |symbol| @by_gene[symbol] }
    found.one? ? found.first : nil
  end

  def release
    ReferenceDataRelease.stamp(ClingenSpecification::SOURCE).values.first
  end
end
