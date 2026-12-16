# The order a candidate list is read in.
#
# Until this existed the read API ordered by `first_pass_ordinal, allele_id` —
# which pass surfaced it, then the sequence the ingest happened to assign. On the
# reference trio that is 2,567 rows in essentially arbitrary order, and the
# reviewer's first task is one the pipeline already has the evidence to do: put
# the variants most likely to matter at the top.
#
# **This orders; it never hides.** Every filter in this API narrows a set and says
# what it narrowed by. A sort changes nothing about which variants are in the
# answer, so a weak ranking costs a reader scrolling and can never cost them a
# finding. That asymmetry is why the ordering below is opinionated and the
# thresholds elsewhere in this pipeline are not.
#
# **Four terms, most decisive first**, and each degrades to a no-op rather than to
# a wrong answer on a run that lacks its input — a run with no ACMG stage has every
# row `unclassified`, so the first term ties everywhere and the second decides.
# `availability` reports which terms actually had something to say, because a list
# that came back in ingest order because nothing was annotated looks exactly like
# one that came back ranked.
class CandidateRanking
  EVIDENCE = "evidence".freeze
  # Exomiser's order: how well each gene explains the patient's phenotype, with
  # the variant's own evidence and the family's inheritance (ExomiserRunAnnotator).
  EXOMISER = "exomiser".freeze
  PASS     = "pass".freeze
  POSITION = "position".freeze
  ORDERS   = [ EVIDENCE, EXOMISER, PASS, POSITION ].freeze
  DEFAULT  = EVIDENCE
  EXOMISER_KEY = "exomiser_rank".freeze

  # Where each classification bucket sorts. Deliberately *not*
  # `VariantClassificationFilter::ALL` — that is legend order, which ends with
  # `unclassified` because it is the last swatch to draw. Here `unclassified`
  # sorts above the benign end, for the same reason it is shown by default and the
  # benign classes are not: a variant nothing classified is not a benign variant,
  # and sorting it below one that was actively judged benign buries the rows most
  # in need of a human. A spec pins this list against `ALL` in both directions, so
  # a bucket added to one and not the other fails rather than silently sorting last.
  CLASS_ORDER = [
    VariantClassificationFilter::PATHOGENIC,
    VariantClassificationFilter::LIKELY_PATHOGENIC,
    VariantClassificationFilter::CONFLICTING,
    VariantClassificationFilter::UNCERTAIN,
    VariantClassificationFilter::DRUG_RESPONSE,
    VariantClassificationFilter::RISK,
    VariantClassificationFilter::PROTECTIVE,
    VariantClassificationFilter::UNCLASSIFIED,
    VariantClassificationFilter::LIKELY_BENIGN,
    VariantClassificationFilter::BENIGN
  ].freeze

  # Inheritance strength, and the ordering of the middle two is the decision worth
  # reading twice.
  #
  # `de_novo` is a proven absence in both parents. A proven biallelic or hemizygous
  # state — `hom_recessive`, `x_linked`, or a compound het whose trans is
  # *established* — is the next strongest, and it outranks `de_novo_unconfirmed`
  # on purpose: the deriver emits that label precisely when a parent was a no-call
  # and absence could not be proven, so ranking it above a proven recessive finding
  # would promote the one hypothesis the pipeline has explicitly declined to
  # confirm. `de_novo_low_support` sits with it: both parents were called
  # reference, but the reads fail slivar's de novo test, so the absence is no
  # better established. `unphased` compound het is not in the strong band for the
  # same reason — two rare hets in a gene are on opposite copies about half the time.
  INHERITANCE_SQL = <<~SQL.squish.freeze
    CASE
      WHEN run_variants.inheritance = '#{RunVariant::DE_NOVO}' THEN 0
      WHEN run_variants.inheritance IN ('#{RunVariant::HOM_RECESSIVE}', '#{RunVariant::X_LINKED}')
        OR run_variants.comp_het_status IN (#{RunVariant::COMP_HET_TRANS.map { |s| "'#{s}'" }.join(', ')})
        THEN 1
      WHEN run_variants.inheritance IN ('#{RunVariant::DE_NOVO_UNCONFIRMED}', '#{RunVariant::DE_NOVO_LOW_SUPPORT}') THEN 2
      ELSE 3
    END
  SQL

  # Did the patient's own phenotype overlap what this gene is known to cause?
  #
  # Three states and only two ranks, which is correct here: `PhenotypeMatch` writes
  # an object on a hit, an explicit `null` for a gene it checked and did not match,
  # and nothing at all when no phenotype was recorded. The last two both mean "this
  # is not evidence of a fit" and tie; only the object promotes. The *distinction*
  # between them still matters and is preserved — PP4 and ClinGen section 5 read
  # all three differently, and the payload the panel renders carries the difference.
  PHENOTYPE_SQL = <<~SQL.squish.freeze
    CASE WHEN jsonb_typeof(#{CandidateAnnotationJoin::ALIAS}.payload -> 'phenotype_match') = 'object'
         THEN 0 ELSE 1 END
  SQL

  # A call judged a likely artifact (CallConfidence) sorts after every other
  # row, in every order, and keeps its place among the artifacts by that order.
  # It is still listed: the order hides nothing.
  ARTIFACT_SQL = <<~SQL.squish.freeze
    CASE WHEN #{CandidateAnnotationJoin::ALIAS}.payload ->> 'call_verdict' = '#{CallConfidence::LIKELY_ARTIFACT}'
         THEN 1 ELSE 0 END
  SQL

  FREQUENCY_KEYS = %w[gnomad_genome_all gnomad_exome_all].freeze
  CLASSIFICATION_KEYS = %w[acmg_classification cnv_classification clinvar_clnsig].freeze
  PHENOTYPE_KEY = "phenotype_match".freeze
  CALL_VERDICT_KEY = "call_verdict".freeze

  class << self
    # Parse the wire value. Anything unrecognised falls back to the default rather
    # than erroring, so a stale bookmark reorders a list instead of 500ing.
    #
    # With a run, the default is Exomiser's order where the run has one: a
    # submitter who gave the patient's phenotype gets the list ranked against it
    # without asking. Asking for Exomiser's order on a run without it gives the
    # evidence order, and the response's `sort` says so.
    def requested(param, run = nil)
      value = param.to_s.strip.downcase
      ranked = run && exomiser?(run)
      return ranked ? EXOMISER : DEFAULT unless ORDERS.include?(value)

      value == EXOMISER && run && !ranked ? DEFAULT : value
    end

    # The orders this run can be read in.
    def available(run)
      exomiser?(run) ? ORDERS : ORDERS - [ EXOMISER ]
    end

    def exomiser?(run)
      Array(run.available_fields).include?(EXOMISER_KEY)
    end

    def apply(scope, run, order)
      case order
      when PASS     then sunk(scope, run).order(:first_pass_ordinal, :allele_id)
      when POSITION
        sunk(scope, run).joins(:allele).order("alleles.chromosome_accession", "alleles.pos", :allele_id)
      when EXOMISER then exomiser_order(scope, run)
      else evidence_order(scope, run)
      end
    end

    # The 1-based place of one allele in `scope` read in `order`, or nil when
    # the allele is not in it. Read off the list's own ORDER BY rather than a
    # rebuilt one, so it cannot drift from the page the list would show: every
    # order ends on allele_id, so it is total. Nil too when the scope holds more
    # than `limit` rows, where the sort is not worth running for one answer.
    def position(scope, run, order, allele_id, limit:)
      ids = apply(scope, run, order).limit(limit + 1).pluck(Arel.sql("run_variants.allele_id"))
      return nil if ids.size > limit

      index = ids.index(allele_id)
      index && index + 1
    end

    # Which ranking terms this run can actually answer with.
    #
    # A term with no input does not misorder anything — it ties across every row
    # and the next term decides — but a reader has to be able to tell a list that
    # is ranked from one that fell through to `first_pass_ordinal` because no stage
    # ever ran. Reported beside the rows for the same reason `unavailable_fields`
    # is reported beside a pass.
    def availability(run)
      fields = Array(run.available_fields)
      {
        classification: fields.intersect?(CLASSIFICATION_KEYS),
        phenotype: fields.include?(PHENOTYPE_KEY),
        inheritance: run.capabilities[:inheritance] != "none",
        frequency: fields.intersect?(FREQUENCY_KEYS),
        call_confidence: fields.include?(CALL_VERDICT_KEY)
      }
    end

    private

    def evidence_order(scope, run)
      sunk(scope, run).order(Arel.sql(evidence_terms_sql))
    end

    # Likely artifacts last, whatever the order (ARTIFACT_SQL).
    def sunk(scope, run)
      CandidateAnnotationJoin.apply(scope, run).order(Arel.sql("#{ARTIFACT_SQL} ASC"))
    end

    # Exomiser ranks genes, so the variants of one gene share a rank: the ones
    # that counted towards the gene's score come first, then its higher-scoring
    # variants. A candidate Exomiser did not rank sorts after every one it did,
    # in the evidence order, which also breaks any tie left.
    def exomiser_order(scope, run)
      sunk(scope, run).order(
        Arel.sql(<<~SQL.squish)
          #{numeric_field(EXOMISER_KEY)} ASC NULLS LAST,
          CASE WHEN #{text_field('exomiser_contributing')} = 'true' THEN 0 ELSE 1 END ASC,
          #{numeric_field('exomiser_variant_score')} DESC NULLS LAST,
          #{evidence_terms_sql}
        SQL
      )
    end

    def evidence_terms_sql
      <<~SQL.squish
        #{class_rank_sql} ASC,
        #{PHENOTYPE_SQL} ASC,
        #{INHERITANCE_SQL} ASC,
        #{frequency_sql} ASC NULLS FIRST,
        run_variants.first_pass_ordinal ASC NULLS LAST,
        run_variants.allele_id ASC
      SQL
    end

    def text_field(key)
      CandidateAnnotationJoin.field(ActiveRecord::Base.connection.quote(key))
    end

    # Guarded as frequency_sql guards its cast: the payload is schemaless.
    def numeric_field(key)
      text = text_field(key)
      "CASE WHEN #{text} ~ #{ActiveRecord::Base.connection.quote(FilterSetEvaluator::NUMERIC_TEXT)} THEN #{text}::numeric END"
    end

    # Built from VariantClassificationFilter::BUCKET_SQL rather than from the raw
    # payload, so the rank a variant sorts under and the colour it is painted can
    # never disagree — the same discipline that keeps the legend and the filter
    # reading one CASE.
    def class_rank_sql
      whens = CLASS_ORDER.each_with_index.map { |bucket, index| "WHEN '#{bucket}' THEN #{index}" }
      "CASE (#{VariantClassificationFilter::BUCKET_SQL}) #{whens.join(' ')} ELSE #{CLASS_ORDER.size} END"
    end

    # Rarest first, and **absent from every dataset sorts first of all**.
    #
    # This is `lt_or_null`'s reasoning as an ORDER BY: a variant absent from gnomAD
    # is more interesting than a rare one, not less, and a rare-disease list that
    # sorted novel variants to the bottom would bury the class the whole pipeline
    # exists to surface. It also makes the term self-cancelling where gnomAD never
    # ran — every row is NULL, every row ties, and the next term decides.
    #
    # **`GREATEST`, not `LEAST`.** Both ignore NULLs in Postgres, so the two agree
    # wherever only one dataset answered — `GREATEST(NULL, 0.26)` and
    # `LEAST(NULL, 0.26)` are both 0.26, and a variant absent from the exomes is
    # ranked on the genomes either way. They diverge only where *both* answered and
    # disagree, and there the higher number is the one to rank on: an allele at
    # 0.0001 in the exomes and 0.26 in the genomes is common, and taking the lower
    # would promote it to the top of a rare-disease list on the strength of the
    # smaller, capture-biased callset.
    #
    # This is the 2026-08-22 whole-trio finding generalized. That defect was a
    # *filter* reading one dataset's ceiling and letting 3,295 variants through at
    # a median genome AF of 26%; the lesson — never let one dataset's number stand
    # in for the population — is the same one a sort has to obey, with a cheaper
    # consequence, since a ranking can bury a variant but cannot drop it.
    #
    # The cast is guarded exactly as `FilterSetEvaluator#jsonb_expr` guards it: the
    # payload is schemaless and a non-numeric value there raises
    # `invalid input syntax for type numeric` on the first row that has one. NULL
    # is the truthful answer for a value that is not a frequency, and it sorts with
    # the novel variants rather than silently at the far end.
    def frequency_sql
      connection = ActiveRecord::Base.connection
      pattern = connection.quote(FilterSetEvaluator::NUMERIC_TEXT)
      casts = FREQUENCY_KEYS.map do |key|
        text = CandidateAnnotationJoin.field(connection.quote(key))
        "CASE WHEN #{text} ~ #{pattern} THEN #{text}::numeric END"
      end
      "GREATEST(#{casts.join(', ')})"
    end
  end
end
