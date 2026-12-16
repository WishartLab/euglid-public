# Compiles a filter_set `definition` (an expression tree) to SQL and evaluates it
# against ONE run, returning the matching run_variant ids. This is what turns "three
# filter passes over the same table" from three full-file re-scans into three indexed
# queries.
#
# Grammar (JSON):
#   { "all": [ node, ... ] }                      logical AND
#   { "any": [ node, ... ] }                      logical OR
#   { "not": node }                               negation
#   { "field": "site_depth", "op": "gt", "value": 10 }            a run-level predicate
#   { "field": "genotype_quality", "op": "gte", "value": 20,
#     "sample": "proband" }                       a per-sample predicate
#   { "field": "gnomad_exome_all", "op": "lt_or_null", "value": 0.001 }   an annotation predicate
#
# Operators: eq ne in not_in gt gte lt lte between present absent lt_or_null.
#
#   lt_or_null is the one that matters most. A variant absent from gnomAD has NULL
#   frequency and is MORE interesting, not less — a plain `< 0.001` silently drops
#   exactly the novel variants a rare-disease study exists to find. `lt_or_null`
#   keeps them.
#
# Availability is honest. A field the run does not carry (per available_fields) or a
# sample role it lacks makes the whole evaluation non-evaluable — result.matched_ids is
# nil and result.unavailable lists what was missing — rather than compiling to a
# predicate that silently matches nothing. The caller (pass runner / UI) surfaces that.
class FilterSetEvaluator
  # Physical locations of canonical fields. Anything not listed is an annotation
  # payload key (allele_annotations.payload ->> key).
  RUN_VARIANT_COLUMNS = %w[
    filter_status site_depth qual vqslod fs qd mq mq_rank_sum read_pos_rank_sum
    gq_mean culprit multi_allelic inheritance pp_dnm dng_confidence first_pass_ordinal
    comp_het_group comp_het_status
  ].freeze
  VARIANT_CALL_COLUMNS = %w[
    zygosity depth genotype_quality allele_depth_ref allele_depth_alt vaf phase_set
    genotype phased phred_likelihoods
  ].freeze

  # Derived by the pipeline itself, never sourced from the input file, so always present
  # (a NULL is a real answer here, not "unavailable"). Everything else is checked
  # against run.available_fields.
  #
  # `multi_allelic` used to be on this list and is not derived: it comes from the
  # submitted record. On a file split by a bcftools too old for `--old-rec-tag` the
  # pre-split ALT count is simply gone, and the ingest wrote `false` — a definite
  # answer about a site nobody examined (F1b). It is now published per run, when
  # the run can answer it, and a run that cannot reports NOT EVALUATED.
  ALWAYS_AVAILABLE = %w[first_pass_ordinal
                        comp_het_group comp_het_status].freeze

  # inheritance is derived too, but it is the one derived field whose NULL is not
  # always an answer. InheritanceDeriver dispatches on study_design and leaves a
  # singleton, cohort or sites-only run untouched on purpose — "Runs it can't reason
  # about are left untouched rather than labelled unknown on every row". Treating
  # that as a real NULL is the same mistake as recording an unqueried annotation as
  # absent: `inheritance in [de_novo, ...]` then compiles to a predicate matching
  # nothing, and a pass that cannot be applied reports zero candidates instead of
  # saying so. AnalysisRun#capabilities already tells the UI `inheritance: "none"`
  # for these runs; this is the filter engine agreeing with it.
  INHERITANCE_FIELD = "inheritance".freeze

  # Not a column and not a payload key: a set-membership test against gene_panels,
  # joined on the gene_symbol the annotation carries. Values are panel slugs.
  #
  # It gets its own category because its availability has two halves. The run must
  # carry gene_symbol *and* the named panel must exist — a cascade referencing a
  # panel nobody built has to say so, exactly as it does for a missing field,
  # rather than compiling to a predicate that matches nothing.
  # An INFO key from the submitted VCF that has no canonical column, resolved
  # against run_variants.extra. The prefix is the whole disambiguation: it cannot
  # collide with a column or an annotation payload key, and it says in the filter
  # definition itself that this value came from the input file rather than from a
  # catalog we control.
  #
  # Not indexed. extra is jsonb with no expression index, and which keys a run
  # carries is only known at ingest, so there is nothing to index in advance. Use
  # these as an AND-component beside a predicate that can use an index rather than
  # as the sole filter over millions of rows.
  INFO_PREFIX = "info.".freeze

  GENE_PANEL_FIELD = "gene_panel".freeze
  GENE_PANEL_OPS = %w[eq ne in not_in].freeze
  GENE_SYMBOL_KEY = "gene_symbol".freeze
  # A CNV has no `gene_symbol`. The consequence engine skips symbolic ALTs — a
  # `<DEL>` converted as if it were a substitution is silently wrong — so the
  # genes under a copy-number call come from an interval overlap instead, under
  # their own key. A panel has to read both or a gene-panel pass silently excludes
  # every CNV, which looks like "no CNV hit the panel".
  CNV_GENE_SYMBOLS_KEY = "cnv_gene_symbols".freeze
  # Nor does an insertion, inversion or breakend, and the structural source
  # reads only copy-number changes: their genes are AnnotSV's
  # (StructuralRunAnnotator), under a third key.
  SV_GENE_SYMBOLS_KEY = "sv_gene_symbols".freeze
  GENE_SYMBOL_KEYS = [ GENE_SYMBOL_KEY, CNV_GENE_SYMBOLS_KEY, SV_GENE_SYMBOLS_KEY ].freeze

  NUMERIC_OPS = %w[gt gte lt lte between lt_or_null].freeze

  # What Postgres will accept as `numeric`, tested before it is asked to. Kept
  # deliberately permissive at both ends:
  #
  #   * scientific notation, because VCF floats and gnomAD frequencies are written
  #     that way (`1.5e-8`), and a pattern without it would newly discard the
  #     rarest variants — the ones a rare-disease study exists to find
  #   * surrounding whitespace, because `' 1 '::numeric` already worked and this
  #     guard must not start rejecting values the cast used to accept
  #
  # `.` (VCF's missing value), `NaN` and `Infinity` all fall outside it and become
  # NULL, which is what they mean.
  #
  # **Written with `{0,1}` rather than `?` on purpose.** This string is embedded in
  # SQL that goes through `sanitize_sql_array`, which reads every `?` as a bind
  # placeholder — the natural spelling of this pattern has four of them and fails
  # with "wrong number of bind variables (1 for 5)". `??` escapes one, but a regex
  # written half in one convention and half in another is a trap for whoever edits
  # it next.
  NUMERIC_TEXT = '^\s*[+-]{0,1}(\d+\.{0,1}\d*|\.\d+)([eE][+-]{0,1}\d+){0,1}\s*$'.freeze
  VALID_OPS   = %w[eq ne in not_in gt gte lt lte between present absent lt_or_null
                   contains not_contains].freeze

  # Several fields hold a delimited list rather than one value: GIAB writes
  # `difficultregion=AllTandemRepeats,SimpleRepeat`, ANNOVAR writes
  # `typeseq=exonic;splicing`. `contains` tests membership on delimiter
  # boundaries, so it cannot match a substring of a neighbouring item the way a
  # LIKE would -- `contains "SimpleRepeat"` does not fire on "NotSimpleRepeatish".
  LIST_SEPARATORS = ",;".freeze

  DEFAULT_SAMPLE_ROLE = Sample::PROBAND

  # The compiled relation, not its rows.
  #
  # This used to carry the ids themselves. On the reference trio's narrow cascade
  # that is a few thousand and nobody noticed; a relaxed or exploratory pass over
  # 5.3M rows builds a multi-million-element Ruby array and then an `IN` list to
  # match, and nothing bounds it. Handing back the relation lets the one caller
  # that only needs a count and an update — PassRunner — leave the rows in
  # Postgres, while a caller that genuinely wants ids can still ask.
  #
  # `matched_ids` and `count` are each one query, memoized, so asking twice is
  # free and asking never costs nothing. A relation of nil means the pass could
  # not be evaluated, and both answers stay nil rather than becoming zero — the
  # distinction the whole cascade rests on.
  Result = Struct.new(:relation, :unavailable, keyword_init: true) do
    def evaluable? = unavailable.empty?

    def matched_ids
      return nil unless relation
      @matched_ids ||= relation.pluck("run_variants.id")
    end

    def count
      return nil unless relation
      @count ||= relation.count("run_variants.id")
    end
  end

  class DefinitionError < StandardError; end

  # The annotation keys a definition reads, for a caller that gathers them for
  # several passes into one payload table (RunPayloads.payload_table!).
  def self.payload_keys(run, definition) = new(run, definition).annotation_keys

  # `payload_table:` names a table of (allele_id, payload) already holding the
  # merged value of every annotation key this definition reads, so the pass joins
  # that instead of reading each allele's own row and its base (RunPayloads).
  def initialize(run, definition, payload_table: nil)
    @run = run
    @payload_table = payload_table
    @definition = definition.is_a?(String) ? JSON.parse(definition) : definition
    @available = run.available_fields.to_set + ALWAYS_AVAILABLE
    if run.supports_full_inheritance? || run.supports_partial_inheritance?
      @available << INHERITANCE_FIELD
    end
    @sample_ids = run.samples.where.not(pedigree_role: nil).pluck(:pedigree_role, :id).to_h
    @roles = {}            # role => alias suffix, filled during analysis
    @uses_annotation = false
    @panel_ids = {}        # leaf node object_id => resolved gene_panel ids
    @payload_keys = []
  end

  def annotation_keys
    analyze(@definition)
    @payload_keys
  end

  def evaluate
    unavailable = analyze(@definition)     # collects joins/roles + missing fields
    return Result.new(relation: nil, unavailable: unavailable) if unavailable.any?

    where_sql, binds = compile(@definition)
    # `distinct` here rather than at each use: the joins this compiles — one per
    # sample role, plus allele_annotations — can multiply a run_variant into
    # several rows, and every consumer wants variants rather than join products.
    rel = base_relation.where(where_sql, *binds).distinct
    Result.new(relation: rel, unavailable: [])
  end

  private

  # --- Pass 1: analyze (validate ops, resolve fields, collect joins + unavailable) ---

  def analyze(node)
    if node.key?("all") || node.key?("any")
      (node["all"] || node["any"]).flat_map { |n| analyze(n) }.uniq
    elsif node.key?("not")
      analyze(node["not"])
    elsif node.key?("field")
      analyze_leaf(node)
    else
      raise DefinitionError, "unrecognized node: #{node.inspect}"
    end
  end

  def analyze_leaf(node)
    field = node["field"].to_s
    op = node["op"].to_s
    raise DefinitionError, "unknown operator #{op.inspect}" unless VALID_OPS.include?(op)

    if field == GENE_PANEL_FIELD
      analyze_gene_panel(node, op)
    elsif field.start_with?(INFO_PREFIX)
      available?(field) ? [] : [ "field:#{field}" ]
    elsif VARIANT_CALL_COLUMNS.include?(field)
      role = (node["sample"] || DEFAULT_SAMPLE_ROLE).to_s
      unavail = []
      unavail << "field:#{field}" unless available?(field)
      unavail << "sample_role:#{role}" unless @sample_ids.key?(role)
      @roles[role] ||= @roles.size if unavail.empty?
      unavail
    elsif RUN_VARIANT_COLUMNS.include?(field)
      available?(field) ? [] : [ "field:#{field}" ]
    else
      # Annotation payload key.
      if available?(field)
        @uses_annotation = true
        @payload_keys |= [ field ]
        []
      else
        [ "field:#{field}" ]
      end
    end
  end

  # Resolves panel slugs to ids up front. Doing it here rather than in the SQL
  # keeps the compiled predicate a plain integer test and, more importantly, makes
  # an unknown slug a reportable unavailability instead of an empty join.
  def analyze_gene_panel(node, op)
    unless GENE_PANEL_OPS.include?(op)
      raise DefinitionError,
            "gene_panel supports #{GENE_PANEL_OPS.join(', ')}, not #{op.inspect}"
    end

    slugs = Array(node["value"]).map(&:to_s)
    raise DefinitionError, "gene_panel needs at least one panel slug" if slugs.empty?

    unavail = []
    # Either key answers the question. Requiring both would report NOT EVALUATED
    # on a run that carries one of them and can genuinely resolve the panel.
    unless GENE_SYMBOL_KEYS.any? { |key| available?(key) }
      unavail << "field:#{GENE_SYMBOL_KEY}"
    end

    found = GenePanel.by_slug(slugs).pluck(:slug, :id).to_h
    (slugs - found.keys).each { |slug| unavail << "gene_panel:#{slug}" }

    if unavail.empty?
      @uses_annotation = true
      @payload_keys |= GENE_SYMBOL_KEYS
      @panel_ids[node.object_id] = slugs.map { |s| found.fetch(s) }
    end
    unavail
  end

  def available?(field)
    @available.include?(field)
  end

  # --- Pass 2: compile to SQL --------------------------------------------------

  def base_relation
    rel = RunVariant.where(analysis_run_id: @run.id)
    @roles.each do |role, suffix|
      sid = @sample_ids.fetch(role)
      rel = rel.joins(sanitize(
        "INNER JOIN variant_calls vc#{suffix} " \
        "ON vc#{suffix}.allele_id = run_variants.allele_id AND vc#{suffix}.sample_id = ?", sid
      ))
    end
    if @uses_annotation && @payload_table
      return rel.joins("LEFT JOIN #{@payload_table} aa ON aa.allele_id = run_variants.allele_id")
    end
    if @uses_annotation
      source_key = if @run.annotation_provider == AnalysisRun::PROVIDER_NATIVE
        AlleleAnnotation::NATIVE_SOURCE
      else
        @run.annotation_profile&.key
      end
      rel = rel.joins(
        "LEFT JOIN allele_annotations aa " \
        "ON aa.allele_id = run_variants.allele_id " \
        "AND aa.analysis_run_id = run_variants.analysis_run_id " \
        "AND aa.source_key = #{connection.quote(source_key)}"
      )
      # The shared cache row the run's catalog fields live in, for a run annotated
      # in reference mode; payload keys then read through #payload_field.
      base = RunPayloads.base_join_sql(@run, BASE_ALIAS, "run_variants.allele_id")
      rel = rel.joins(base) if base
    end
    rel
  end

  BASE_ALIAS = "aab".freeze

  # One annotation key as text, from the run's own row or its base (RunPayloads).
  def payload_field(quoted_key)
    based = RunPayloads.base_snapshot(@run) && !@payload_table
    RunPayloads.field_sql("aa", (BASE_ALIAS if based), quoted_key)
  end

  def compile(node)
    if node.key?("all")
      combine("AND", node["all"])
    elsif node.key?("any")
      combine("OR", node["any"])
    elsif node.key?("not")
      sql, binds = compile(node["not"])
      [ "NOT (#{sql})", binds ]
    else
      leaf(node)
    end
  end

  def combine(op, nodes)
    parts = nodes.map { |n| compile(n) }
    [ parts.map { |sql, _| "(#{sql})" }.join(" #{op} "), parts.flat_map { |_, b| b } ]
  end

  def leaf(node)
    field = node["field"].to_s
    op    = node["op"].to_s
    value = node["value"]
    return gene_panel_leaf(node, op) if field == GENE_PANEL_FIELD

    col   = column_expr(field, op, value, node)

    case op
    when "eq"         then [ "#{col} = ?", [ value ] ]
    when "ne"         then [ "#{col} <> ?", [ value ] ]
    when "in"         then [ "#{col} IN (?)", [ Array(value) ] ]
    when "not_in"     then [ "#{col} NOT IN (?)", [ Array(value) ] ]
    when "gt"         then [ "#{col} > ?", [ value ] ]
    when "gte"        then [ "#{col} >= ?", [ value ] ]
    when "lt"         then [ "#{col} < ?", [ value ] ]
    when "lte"        then [ "#{col} <= ?", [ value ] ]
    when "between"    then [ "#{col} BETWEEN ? AND ?", [ value[0], value[1] ] ]
    when "present"    then [ "#{col} IS NOT NULL", [] ]
    when "absent"     then [ "#{col} IS NULL", [] ]
    when "lt_or_null" then [ "(#{col} < ? OR #{col} IS NULL)", [ value ] ]
    when "contains"     then [ list_member(col), [ value ] ]
    when "not_contains" then [ "NOT #{list_member(col)}", [ value ] ]
    end
  end

  # Normalize the separators to one, split, and test set membership. The value is
  # a bind parameter throughout -- no regex is built from it, so a value carrying
  # regex metacharacters is matched literally rather than interpreted.
  def list_member(col)
    "(? = ANY(string_to_array(translate(#{col}, #{connection.quote(LIST_SEPARATORS)}, " \
      "#{connection.quote(',' * LIST_SEPARATORS.length)}), ',')))"
  end

  # ANNOVAR occasionally emits a `;`-joined symbol for a variant spanning two gene
  # models — 11 of 200,000 on the reference trio, usually the same symbol twice but
  # sometimes two genuinely different genes. Splitting means the second gene can
  # put the variant on a panel; matching the raw string would drop it. On the
  # 99.5% that are a plain symbol, string_to_array yields a one-element array and
  # the test is an ordinary equality against the (gene_panel_id, gene_symbol)
  # index.
  def gene_panel_leaf(node, op)
    ids = @panel_ids.fetch(node.object_id)
    # concat_ws skips nulls, so a run with only one of the two keys yields that
    # one's list rather than a string with a stray separator. An SNV contributes
    # its gene_symbol, a CNV its overlapped genes, and both split the same way.
    # The two keys are constants, quoted in place rather than bound: read through
    # the base snapshot each appears three times in the expression.
    gene = payload_field(connection.quote(GENE_SYMBOL_KEY))
    cnv_genes = payload_field(connection.quote(CNV_GENE_SYMBOLS_KEY))
    sv_genes = payload_field(connection.quote(SV_GENE_SYMBOLS_KEY))
    symbols = "string_to_array(concat_ws(';', #{gene}, #{cnv_genes}, #{sv_genes}), ';')"
    exists = "EXISTS (SELECT 1 FROM gene_panel_members gpm " \
             "WHERE gpm.gene_panel_id IN (?) " \
             "AND gpm.gene_symbol = ANY(#{symbols}))"
    negated = %w[ne not_in].include?(op)
    [ negated ? "NOT #{exists}" : exists, [ ids ] ]
  end

  # A safe SQL expression for a field. Column names come from the whitelists above;
  # annotation keys are quoted, never interpolated raw.
  def column_expr(field, op, value, node)
    if field.start_with?(INFO_PREFIX)
      key = connection.quote(field.delete_prefix(INFO_PREFIX))
      jsonb_expr("run_variants.extra", key, op, value)
    elsif RUN_VARIANT_COLUMNS.include?(field)
      "run_variants.#{field}"
    elsif VARIANT_CALL_COLUMNS.include?(field)
      role = (node["sample"] || DEFAULT_SAMPLE_ROLE).to_s
      "vc#{@roles.fetch(role)}.#{field}"
    else
      annotation_expr(connection.quote(field), op, value)
    end
  end

  # jsonb_expr's rule, over a key that may live in the run's base snapshot.
  def annotation_expr(quoted_key, op, value)
    text = payload_field(quoted_key)
    return text unless NUMERIC_OPS.include?(op) || value.is_a?(Numeric)

    "CASE WHEN #{text} ~ #{connection.quote(NUMERIC_TEXT)} THEN #{text}::numeric END"
  end

  # A jsonb key read as text, cast to numeric only where it actually holds one.
  #
  # jsonb is schemaless and the values in it come from the submitted file, so
  # nothing guarantees the key a filter names holds a number. Postgres raises
  # `invalid input syntax for type numeric` on the first row that does not — and it
  # may evaluate the cast on rows the other AND-terms would have excluded, so a
  # single `INFO/PLATFORMS=Illumina,PacBio` turned `info.platforms gte 3` into a
  # 500 rather than a non-match.
  #
  # The guarded cast yields NULL there instead, which is the truthful answer: this
  # row carries no numeric value under that key. Every comparison operator reads
  # NULL as no-match, and `lt_or_null` reads it as "unknown" — which is exactly
  # what an unparseable frequency is, and the conservative direction for a rarity
  # filter, since it surfaces the variant for review rather than dropping it.
  def jsonb_expr(column, quoted_key, op, value)
    text = "(#{column} ->> #{quoted_key})"
    return text unless NUMERIC_OPS.include?(op) || value.is_a?(Numeric)

    "CASE WHEN #{text} ~ #{connection.quote(NUMERIC_TEXT)} THEN #{text}::numeric END"
  end

  def sanitize(sql, *binds)
    ActiveRecord::Base.sanitize_sql_array([ sql, *binds ])
  end

  def connection
    ActiveRecord::Base.connection
  end
end
