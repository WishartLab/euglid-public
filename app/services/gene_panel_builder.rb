# Resolves a panel definition into a concrete member list.
#
# Two sources today:
#
#   * `manual` — an explicit gene list. What a lab pastes in from a commercial
#     panel or a paper's supplementary table.
#   * `hpo` — seed HPO terms, expanded down the ontology, then mapped to genes
#     through HPO's own gene-to-phenotype annotations.
#
# **Why descendants.** HPO is a DAG and gene-phenotype annotations are attached at
# whatever level the curator judged right, so a gene causing "Infantile spasms"
# is not annotated to "Seizure" even though every reader would expect a seizure
# panel to include it. Taking the seeds literally silently drops those genes. On
# the eight neonatal-encephalopathy terms this study uses, the closure is 552
# terms and the difference is 1,917 genes literal vs 2,207 expanded — 290 genes,
# 15%, that a literal reading would have missed.
#
# Expansion is a flag rather than a default-on assumption, because a lab pasting
# a deliberately narrow term list should be able to mean it.
class GenePanelBuilder
  class MissingKnowledge < StandardError; end

  HPO_SOURCE = "hpo_gene_phenotype".freeze
  ONTOLOGY   = "HP".freeze

  Result = Data.define(:panel, :genes, :terms_expanded, :seeds)

  def self.from_hpo(slug:, name:, terms:, description: nil, expand_descendants: true)
    new.build_from_hpo(slug:, name:, terms:, description:, expand_descendants:)
  end

  def self.from_genes(slug:, name:, genes:, description: nil)
    new.build_from_genes(slug:, name:, genes:, description:)
  end

  def build_from_hpo(slug:, name:, terms:, description:, expand_descendants:)
    seeds = Array(terms).map { |t| t.to_s.strip.upcase }.reject(&:empty?).uniq
    raise ArgumentError, "no HPO terms given" if seeds.empty?

    known = ReferenceTerm.where(ontology: ONTOLOGY, term_id: seeds).pluck(:term_id)
    if known.empty?
      raise MissingKnowledge,
            "no HPO terms loaded — run `rake annotations:load_knowledge` first"
    end
    unknown = seeds - known
    raise ArgumentError, "unknown HPO term(s): #{unknown.join(', ')}" if unknown.any?

    closure = expand_descendants ? descendants_of(seeds) : seeds
    rows = gene_rows_for(closure, seeds)
    raise MissingKnowledge, "no gene-phenotype records loaded for these terms" if rows.empty?

    panel = upsert_panel!(
      slug:, name:, description:, source: GenePanel::SOURCE_HPO,
      definition: { "hpo_terms" => seeds, "expand_descendants" => expand_descendants,
                    "terms_in_closure" => closure.size }
    )
    replace_members!(panel, rows)
    Result.new(panel: panel, genes: rows.size, terms_expanded: closure.size, seeds: seeds)
  end

  def build_from_genes(slug:, name:, genes:, description:)
    symbols = Array(genes).map { |g| g.to_s.strip }.reject(&:empty?).uniq
    raise ArgumentError, "no genes given" if symbols.empty?

    panel = upsert_panel!(
      slug:, name:, description:, source: GenePanel::SOURCE_MANUAL,
      definition: { "gene_count" => symbols.size }
    )
    rows = symbols.map { |s| { gene_symbol: s, ncbi_gene_id: nil, evidence: {} } }
    replace_members!(panel, rows)
    Result.new(panel: panel, genes: rows.size, terms_expanded: 0, seeds: [])
  end

  private

  # Every term at or below the seeds, walked over HPO's is_a edges.
  #
  # The loader stores `is_a` as a bare string when a term has one parent and an
  # array when it has several, which is how the OBO file itself reads; both shapes
  # have to be unrolled or the 3,609 multi-parent terms lose all but one edge and
  # whole branches drop out of the closure.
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

  # One row per gene, carrying which of the caller's seed terms put it there and
  # how many annotations backed it. `direct` distinguishes a gene annotated to a
  # seed itself from one reached only through a descendant, which is the first
  # thing a curator trimming a panel wants to sort on.
  def gene_rows_for(closure, seeds)
    seed_set = seeds.to_set
    records = ReferenceEvidenceRecord
      .where(source: HPO_SOURCE, phenotype_id: closure)
      .where.not(gene_symbol: nil)
      .pluck(:gene_symbol, :gene_id, :phenotype_id)

    records.group_by(&:first).map do |symbol, rows|
      matched = rows.map(&:last).uniq
      { gene_symbol: symbol,
        ncbi_gene_id: rows.filter_map { |r| r[1] }.first,
        evidence: { "hpo_terms" => matched.sort.first(25),
                    "term_count" => matched.size,
                    "annotation_count" => rows.size,
                    "direct" => matched.any? { |t| seed_set.include?(t) } } }
    end
  end

  def upsert_panel!(slug:, name:, description:, source:, definition:)
    panel = GenePanel.find_or_initialize_by(slug: slug.to_s)
    panel.assign_attributes(name: name, description: description, source: source,
                            definition: definition, built_at: Time.current)
    panel.save!
    panel
  end

  def replace_members!(panel, rows)
    now = Time.current
    GenePanelMember.transaction do
      panel.gene_panel_members.delete_all
      rows.each_slice(5_000) do |slice|
        GenePanelMember.insert_all(
          slice.map { |r| r.merge(gene_panel_id: panel.id, created_at: now, updated_at: now) }
        )
      end
      panel.update!(gene_count: rows.size)
    end
    # delete_all leaves the association marked loaded-and-empty, and insert_all
    # goes around it, so a caller reading panel.gene_panel_members next would be
    # served the stale empty target rather than the rows just written.
    panel.gene_panel_members.reset
  end
end
