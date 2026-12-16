# Does this gene explain this patient's phenotype?
#
# The pipeline has known since the reference knowledge landed what each gene is
# annotated to cause. F9/E3 supplied the other half — what the patient has — and
# this is where the two meet. Two callers need the answer: ACMG PP4, and ClinGen
# CNV section 5, and both need it as a *payload field* rather than a query,
# because AcmgEvidence is pure by contract and ClingenCnvScore reads only what it
# was handed.
#
# **Down the ontology, not up.** HPO is a DAG and curators annotate genes at
# whatever level of detail the evidence supports, so a gene causing "Infantile
# spasms" is not annotated to "Seizure". Taking a patient's terms literally
# silently drops those genes — on the eight neonatal-encephalopathy terms this
# project's reference study uses, the closure is 552 terms and the difference is
# 290 genes. GenePanelBuilder learned this first and this reuses its expansion.
#
# **Overlap is not specificity, and PP4 asks for specificity.** ACMG's PP4 is
# "patient's phenotype is highly specific for a disease with a single genetic
# etiology" — a curator's judgement. Any gene at all overlaps "Seizure", which is
# annotated to thousands. So a match carries the gene count of the *most specific*
# term it matched on, the caller applies a ceiling, and the count travels into the
# evidence string so a reviewer can see what the claim rests on rather than
# trusting a threshold they cannot see.
class PhenotypeMatch
  ONTOLOGY = "HP".freeze
  SOURCE = "hpo_gene_phenotype".freeze

  # How many matched terms to name in the payload. A neonatal encephalopathy panel
  # can match a gene on dozens; the panel shows a few and the count says the rest.
  NAMED_TERMS = 8

  Match = Data.define(:terms, :names, :direct, :min_genes_per_term, :matched_count) do
    def to_payload
      {
        "terms" => terms, "names" => names, "direct" => direct,
        "min_genes_per_term" => min_genes_per_term, "matched_count" => matched_count
      }
    end
  end

  class << self
    # Empty seeds return nil rather than an empty matcher: "the patient has no
    # recorded phenotype" and "the patient's phenotype matched nothing" are
    # different answers and the caller has to be able to tell them apart.
    def for_terms(seeds)
      terms = Array(seeds).map { |t| t.to_s.strip.upcase }.reject(&:empty?).uniq
      terms.empty? ? nil : new(terms)
    end
  end

  attr_reader :seeds

  def initialize(seeds)
    @seeds = seeds
    @seed_set = seeds.to_set
  end

  # The seeds expanded down the ontology. One recursive query per run.
  def closure
    @closure ||= begin
      expanded = descendants_of(@seeds)
      expanded.presence || @seeds
    end
  end

  # Every gene annotated to any term in the closure, and which terms. One query
  # per run: the closure is hundreds of terms and the annotation table is millions
  # of rows, so asking per gene would be a scan per allele.
  def gene_terms
    @gene_terms ||= ReferenceEvidenceRecord
      .where(source: SOURCE, phenotype_id: closure)
      .where.not(gene_symbol: nil)
      .pluck(:gene_symbol, :phenotype_id)
      .each_with_object(Hash.new { |h, k| h[k] = [] }) { |(symbol, term), out|
        out[symbol.to_s.upcase] << term
      }
  end

  # Genes annotated to each matched term, across the *whole* catalog rather than
  # this patient's closure — the specificity of a term is a property of HPO, not
  # of who is being tested.
  def genes_per_term
    @genes_per_term ||= ReferenceEvidenceRecord
      .where(source: SOURCE, phenotype_id: closure)
      .where.not(gene_symbol: nil)
      .distinct.group(:phenotype_id).count(:gene_symbol)
  end

  def loaded?
    ReferenceEvidenceRecord.where(source: SOURCE).exists?
  end

  # nil when none of the genes is annotated to anything in the closure. The caller
  # writes that nil into the payload, where it means "looked up, no overlap" —
  # distinct from the key being absent, which means the patient gave no phenotype.
  def match(symbols)
    matched = Array(symbols).filter_map { |s| gene_terms[s.to_s.upcase] }.flatten.uniq
    return nil if matched.empty?

    Match.new(
      terms: matched.sort.first(NAMED_TERMS),
      names: term_names(matched.sort.first(NAMED_TERMS)),
      # A seed the submitter typed, rather than only a descendant of one. Worth
      # distinguishing: an exact match on what the clinician wrote is a stronger
      # statement than a match three levels down a branch.
      direct: matched.any? { |term| @seed_set.include?(term) },
      min_genes_per_term: matched.filter_map { |term| genes_per_term[term] }.min,
      matched_count: matched.size
    )
  end

  private

  def term_names(ids)
    names = ReferenceTerm.where(ontology: ONTOLOGY, term_id: ids).pluck(:term_id, :name).to_h
    ids.filter_map { |id| names[id] }
  end

  # Lifted from GenePanelBuilder, which needs the identical closure for the
  # identical reason. Kept as a copy rather than extracted into a shared object
  # because the two differ in what they do with it and a premature base class
  # between them would have to be undone the first time either changes.
  def descendants_of(seeds)
    sql = <<~SQL.squish
      WITH RECURSIVE edges AS (
        SELECT t.term_id AS child, split_part(p.value, ' ', 1) AS parent
        FROM reference_terms t
        CROSS JOIN LATERAL (
          SELECT CASE jsonb_typeof(t.payload -> 'is_a')
                   WHEN 'array'  THEN t.payload -> 'is_a'
                   WHEN 'string' THEN jsonb_build_array(t.payload -> 'is_a')
                   ELSE '[]'::jsonb END AS arr
        ) a
        CROSS JOIN LATERAL jsonb_array_elements_text(a.arr) AS p(value)
        WHERE t.ontology = :ontology
      ), closure AS (
        SELECT unnest(ARRAY[:seeds]::text[]) AS term_id
        UNION
        SELECT e.child FROM edges e JOIN closure c ON e.parent = c.term_id
      )
      SELECT term_id FROM closure
    SQL
    ActiveRecord::Base.connection.select_values(
      ApplicationRecord.sanitize_sql_array([ sql, { ontology: ONTOLOGY, seeds: seeds } ])
    )
  end
end
