# The three read-time narrowings a reviewer needs and the read API did not have:
# a keyword search, a gene panel, and the patient's own phenotype.
#
# All three read evidence the pipeline already computes and stores. `gene_panel`
# existed only as a *cascade authoring* field — narrowing by it meant writing a
# `FilterSet` and re-running the passes — and `phenotype_match` was written by its
# own stage, read by ACMG PP4 and ClinGen section 5, and exposed to nobody.
#
# **A narrowing that cannot be evaluated says so.** This is the same contract
# `FilterSetEvaluator` holds to and for the same reason: a run whose gene evidence
# never loaded carries no `hpo_terms`, and searching one returns no rows — which
# is indistinguishable from "no candidate matches" unless the answer says which
# fields it was able to look in. Every method here returns the scope *and* what it
# could not consult.
class CandidateFilter
  MIN_QUERY = 2

  # What a keyword is matched against, and nothing else. Chosen because each is a
  # thing a reviewer types: a gene, a disease, a phenotype term, an ACMG code.
  #
  # `gene_evidence` and `hpo_disease_phenotypes` are deliberately absent. Both are
  # large nested objects — hundreds of ids and per-source sub-objects — and putting
  # them in a substring search would match id fragments and structural keys far
  # more often than anything a person meant, while multiplying the bytes scanned.
  # The named-term fields below carry the same information in the form someone
  # actually searches for.
  SEARCH_FIELDS = {
    "gene_symbol" => "gene",
    "cnv_gene_symbols" => "gene",
    "sv_gene_symbols" => "gene",
    "clinvar_gene_symbol" => "gene",
    "clinvar_conditions" => "condition",
    "hpo_terms" => "phenotype",
    "mondo_terms" => "disease",
    "omim_phenotypes" => "disease",
    "acmg_criteria" => "acmg"
  }.freeze

  # `chr1`, `chr1:948921`, `chr1:948921-950000`. Recognised before the text search
  # because a reviewer pasting a locus out of IGV or a paper means a position, and
  # matching those digits against gene names would answer a question nobody asked.
  LOCUS = /\A(chr[0-9xymt]+|[0-9]{1,2}|[xymt])(?::([\d,]+)(?:\s*-\s*([\d,]+))?)?\z/i

  # An insertion, inversion or breakend's genes are AnnotSV's (StructuralRunAnnotator).
  GENE_KEYS = %w[gene_symbol cnv_gene_symbols sv_gene_symbols].freeze
  PHENOTYPE_KEY = "phenotype_match".freeze
  MATCHED = "matched".freeze
  UNMATCHED = "unmatched".freeze
  PHENOTYPE_STATES = [ MATCHED, UNMATCHED ].freeze

  # A narrowed scope plus the identifiers it could not consult, in the vocabulary
  # `unavailable_fields` already uses on a pass — `field:hpo_terms`,
  # `gene_panel:newgs_neonatal_encephalopathy` — so one reader can read both.
  Result = Data.define(:scope, :unavailable, :applied) do
    def evaluable? = unavailable.empty?
  end

  class << self
    # Free-text search across SEARCH_FIELDS, or a locus when the query looks like
    # one.
    #
    # **Matched against the field's JSON text**, uniformly: `(payload -> 'k')::text`
    # rather than a per-field shape rule. The values behind these keys are a string
    # (`gene_symbol`), an array of strings (`acmg_criteria`) and an array of
    # objects (`hpo_terms`, `{"id","name"}`), and one rule over the rendered text
    # matches all three — `PVS1` finds the criterion, `epilep` finds
    # "Epileptic encephalopathy". The cost is that a query for a JSON structural
    # word could match a key name; the benefit is a rule that can be stated in one
    # sentence and cannot silently skip a field whose shape changed.
    #
    # **Substring, not delimiter-bounded.** `FilterSetEvaluator`'s `contains`
    # operator matches on delimiter boundaries so a cascade predicate cannot fire
    # on a neighbouring token, and that is right for a *filter that decides what a
    # published run reported*. A search box is not that: someone typing `SCN`
    # expects SCN1A and SCN2A, and the gene column is on screen for them to reject
    # a hit they did not want. The two behaviours differ because the consequences
    # of a loose match differ.
    def search(scope, run, query)
      text = query.to_s.strip
      return Result.new(scope: scope, unavailable: [], applied: false) if text.length < MIN_QUERY

      if (locus = text.match(LOCUS))
        return Result.new(scope: locus_scope(scope, locus), unavailable: [], applied: true)
      end

      fields = SEARCH_FIELDS.keys
      available = fields & Array(run.available_fields)
      # Not "no results" — no *searchable field*. A run with none of these annotated
      # cannot answer a keyword question at all, and returning an empty list would
      # report that as "nothing matched".
      return Result.new(scope: scope.none, unavailable: unavailable_for(fields), applied: true) if available.empty?

      Result.new(scope: text_scope(scope, run, available, text),
                 unavailable: unavailable_for(fields - available), applied: true)
    end

    # Narrow to candidates in one or more named gene panels.
    #
    # Reuses the membership test `FilterSetEvaluator#gene_panel_leaf` compiles, so
    # the same panel means the same genes whether it is named in a cascade or in a
    # query string. Availability has the same two halves it has there and both are
    # reported: the run must carry a gene symbol, *and* the panel must exist. A
    # panel nobody built has to say so rather than compiling to a predicate that
    # matches nothing, which reads identically to "no candidate is in this panel".
    def gene_panel(scope, run, slugs)
      wanted = Array(slugs).flat_map { |s| s.to_s.split(",") }.map(&:strip).reject(&:empty?).uniq
      return Result.new(scope: scope, unavailable: [], applied: false) if wanted.empty?

      unavailable = []
      unavailable << "field:gene_symbol" unless Array(run.available_fields).intersect?(GENE_KEYS)
      found = GenePanel.by_slug(wanted).pluck(:slug, :id).to_h
      (wanted - found.keys).each { |slug| unavailable << "gene_panel:#{slug}" }
      return Result.new(scope: scope.none, unavailable: unavailable, applied: true) if unavailable.any?

      Result.new(scope: panel_scope(scope, run, found.values), unavailable: [], applied: true)
    end

    # Narrow by whether the patient's phenotype overlaps what the gene causes.
    #
    # `matched` is the object PhenotypeMatch writes on a hit. `unmatched` is the
    # explicit `null` it writes for a gene it checked and did not match — and
    # *only* that: an allele nobody checked is in neither answer. Collapsing the
    # two would report "we did not look" as "it does not fit", which is the
    # distinction the whole three-state design exists to keep.
    def phenotype(scope, run, state)
      wanted = state.to_s.strip.downcase
      return Result.new(scope: scope, unavailable: [], applied: false) unless PHENOTYPE_STATES.include?(wanted)

      unless Array(run.available_fields).include?(PHENOTYPE_KEY)
        return Result.new(scope: scope.none, unavailable: [ "field:#{PHENOTYPE_KEY}" ], applied: true)
      end

      Result.new(scope: phenotype_scope(scope, run, wanted), unavailable: [], applied: true)
    end

    private

    def unavailable_for(fields) = fields.map { |field| "field:#{field}" }

    # EXISTS rather than a join, for two reasons that both matter here. It cannot
    # fan out — a run may hold two annotation rows per allele, the enrichment
    # stages' `euglid_native_v1` and an annotated table's own profile key — and a
    # duplicated row would inflate `total` on a paged list. And it needs no alias,
    # so it composes with the classification filter and the sort, which do join.
    #
    # Searching *both* source keys is deliberate: a TCAG table's `gene_symbol` is
    # under the profile key while its ClinVar conditions and ACMG criteria are
    # under the native one, and a reviewer searching a gene should not have to know
    # which producer filled the tables.
    #
    # And the run's base row, for a run annotated in reference mode: its gene
    # symbols and HGVS are in the shared cache, not on the run (RunPayloads).
    def annotation_exists(scope, run, condition, *binds)
      snapshot = RunPayloads.base_snapshot(run)
      rows = "sa.analysis_run_id = ?"
      rows_binds = [ run.id ]
      if snapshot
        rows = "(sa.analysis_run_id = ? OR (sa.analysis_run_id IS NULL AND sa.source_key = ? " \
               "AND sa.catalog_snapshot = ?))"
        rows_binds = [ run.id, RunPayloads::SOURCE, snapshot ]
      end
      scope.where(
        ApplicationRecord.sanitize_sql_array([ <<~SQL, *rows_binds, *binds ])
          EXISTS (
            SELECT 1 FROM allele_annotations sa
             WHERE sa.allele_id = run_variants.allele_id
               AND #{rows}
               AND (#{condition})
          )
        SQL
      )
    end

    def text_scope(scope, run, fields, text)
      like = "%#{ActiveRecord::Base.sanitize_sql_like(text)}%"
      connection = ActiveRecord::Base.connection
      clause = fields.map { |field| "(sa.payload -> #{connection.quote(field)})::text ILIKE ?" }.join(" OR ")
      annotation_exists(scope, run, clause, *Array.new(fields.size, like))
    end

    def panel_scope(scope, run, panel_ids)
      # concat_ws skips nulls, so a run carrying only some of the keys yields
      # their lists rather than a string with a stray separator — an SNV
      # contributes its gene_symbol, a CNV its overlapped genes, an inversion the
      # genes AnnotSV put it in, and all split on the same separator. Lifted from
      # FilterSetEvaluator#gene_panel_leaf so the two cannot drift.
      symbols = "string_to_array(concat_ws(';', sa.payload ->> 'gene_symbol', " \
                "sa.payload ->> 'cnv_gene_symbols', sa.payload ->> 'sv_gene_symbols'), ';')"
      annotation_exists(
        scope, run,
        "EXISTS (SELECT 1 FROM gene_panel_members gpm " \
        "WHERE gpm.gene_panel_id IN (?) AND gpm.gene_symbol = ANY(#{symbols}))",
        panel_ids
      )
    end

    def phenotype_scope(scope, run, state)
      test = if state == MATCHED
        "jsonb_typeof(sa.payload -> '#{PHENOTYPE_KEY}') = 'object'"
      else
        "jsonb_typeof(sa.payload -> '#{PHENOTYPE_KEY}') = 'null'"
      end
      annotation_exists(scope, run, test)
    end

    # Resolved against `alleles`, which is indexed on (chromosome_accession, pos) —
    # so a locus query is a range scan where the text search is a filter over the
    # candidate set.
    #
    # Contig normalization goes through `Grch38Contigs.accession_for`, the module
    # the ingester already resolves labels with, so `chr1`, `1`, `X`, `MT` and a
    # bare accession all mean here exactly what they mean at ingest. An
    # unrecognised contig is an empty answer, not an error: the query parsed as a
    # locus, and there is no such locus in this assembly.
    def locus_scope(scope, match)
      label, from, to = match.captures
      accession = Grch38Contigs.accession_for(label)
      return scope.none unless accession

      relation = scope.joins(:allele).where(alleles: { chromosome_accession: accession })
      return relation unless from

      low = from.delete(",").to_i
      # A bare position is a point, not a prefix: `chr1:948921` means that base.
      high = to ? to.delete(",").to_i : low
      relation.where(alleles: { pos: low..high })
    end
  end
end
