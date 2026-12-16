# The run's strongest candidates, for the evidence panel's "Is this the cause?"
# summary (docs/VARIANT_PIPELINE.md, §9ab).
#
# Its fifth point is "nothing else explains it", and about one solved
# rare-disease case in twenty has two genetic diagnoses (Posey et al., NEJM
# 2017), so a reviewer settling on one variant needs to see the others that
# could stand beside it. A strong candidate here is a surfaced variant that is
# suggested or reviewed pathogenic or likely pathogenic, or that counted towards
# one of Exomiser's top EXOMISER_TOP genes. One a reviewer called likely benign
# or benign is not, whatever the suggestion said, and nor is a call judged a
# likely artifact from its reads and site metrics (CallConfidence), unless a
# reviewer called it pathogenic or likely pathogenic.
#
# Nothing here is a judgement: it lists what the suggesters, Exomiser and the
# reviewers already said, so the panel can name the other contenders.
class LeadingCandidates
  LIMIT = 25
  EXOMISER_TOP = 10
  PATHOGENIC_SIDE = [ VariantClassificationFilter::PATHOGENIC, VariantClassificationFilter::LIKELY_PATHOGENIC ].freeze
  REVIEWED_PATHOGENIC = [ VariantAssessment::PATHOGENIC, VariantAssessment::LIKELY_PATHOGENIC ].freeze
  REVIEWED_BENIGN = [ VariantAssessment::LIKELY_BENIGN, VariantAssessment::BENIGN ].freeze

  def self.for(run) = new(run).to_h

  def initialize(run)
    @run = run
  end

  def to_h
    reviewed = VariantAssessment.current.where(analysis_run_id: @run.id).pluck(:allele_id, :classification).to_h
    rows = CandidateAnnotationJoin.apply(@run.run_variants.surfaced, @run)
                                  .where(strong_sql(reviewed))
                                  .where(believed_sql(reviewed))
                                  .order(Arel.sql("#{rank_sql} ASC NULLS LAST, run_variants.allele_id ASC"))
                                  .pluck(Arel.sql("run_variants.allele_id"), Arel.sql("run_variants.comp_het_group"),
                                         Arel.sql(VariantClassificationFilter::BUCKET_SQL), Arel.sql(rank_sql),
                                         Arel.sql(gene_sql))
    candidates = rows.reject { |allele_id, *| REVIEWED_BENIGN.include?(reviewed[allele_id]) }.map do |allele_id, group, bucket, rank, gene|
      { allele_id: allele_id, gene: gene_label(gene), comp_het_group: group, suggested: bucket,
        reviewed: reviewed[allele_id], exomiser_rank: rank&.to_i }
    end
    { total: candidates.size, exomiser_top: EXOMISER_TOP, candidates: candidates.first(LIMIT) }
  end

  private

  def strong_sql(reviewed)
    connection = ActiveRecord::Base.connection
    sides = PATHOGENIC_SIDE.map { |bucket| connection.quote(bucket) }.join(", ")
    contributing = "#{field('exomiser_contributing')} = 'true'"
    clauses = [ "#{VariantClassificationFilter::BUCKET_SQL} IN (#{sides})",
                "(#{rank_sql} <= #{EXOMISER_TOP} AND #{contributing})" ]
    confirmed = reviewed.select { |_, classification| REVIEWED_PATHOGENIC.include?(classification) }.keys
    clauses << "run_variants.allele_id IN (#{confirmed.map(&:to_i).join(', ')})" if confirmed.any?
    clauses.join(" OR ")
  end

  def believed_sql(reviewed)
    artifact = "coalesce(#{field('call_verdict')}, '') = #{ActiveRecord::Base.connection.quote(CallConfidence::LIKELY_ARTIFACT)}"
    confirmed = reviewed.select { |_, classification| REVIEWED_PATHOGENIC.include?(classification) }.keys
    return "NOT (#{artifact})" if confirmed.empty?

    "(NOT (#{artifact}) OR run_variants.allele_id IN (#{confirmed.map(&:to_i).join(', ')}))"
  end

  # A copy-number call's genes arrive as a JSON array.
  def gene_label(value)
    return value.presence unless value.to_s.start_with?("[")

    Array(JSON.parse(value)).first(3).join(", ").presence
  rescue JSON::ParserError
    value
  end

  def field(key) = CandidateAnnotationJoin.field(ActiveRecord::Base.connection.quote(key))

  # Guarded as CandidateRanking guards its casts: the payload is schemaless.
  def rank_sql
    text = field("exomiser_rank")
    "CASE WHEN #{text} ~ #{ActiveRecord::Base.connection.quote(FilterSetEvaluator::NUMERIC_TEXT)} THEN #{text}::numeric END"
  end

  def gene_sql
    "coalesce(#{field('gene_symbol')}, #{field('exomiser_gene')}, #{field('cnv_gene_symbols')}, #{field('sv_gene_symbols')})"
  end
end
