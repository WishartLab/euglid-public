require "digest"

# Buckets a variant by the classification the map actually colours it with, and
# filters a run_variants scope to a chosen set of buckets.
#
# The colour on the glyph and the badge in the table both read
# `acmg_classification || cnv_classification || clinvar_clnsig` — our own call
# under whichever framework applies, falling back to ClinVar where we reached
# none. Filtering has to read the same thing, or the reader hides a colour and
# watches a different set of variants disappear.
#
# `unclassified` is deliberately its own bucket and is shown by default. A
# variant nothing classified is not a benign variant: hiding it with the benign
# ones would turn "not evaluated" into "evaluated and unremarkable", which is
# the one claim this pipeline exists to avoid making.
class VariantClassificationFilter
  PATHOGENIC        = "pathogenic".freeze
  LIKELY_PATHOGENIC = "likely_pathogenic".freeze
  CONFLICTING       = "conflicting".freeze
  UNCERTAIN         = "uncertain_significance".freeze
  DRUG_RESPONSE     = "drug_response".freeze
  RISK              = "risk".freeze
  PROTECTIVE        = "protective".freeze
  LIKELY_BENIGN     = "likely_benign".freeze
  BENIGN            = "benign".freeze
  UNCLASSIFIED      = "unclassified".freeze

  # Legend order: most to least actionable, unclassified last. Every one of
  # these is a colour VariantOverlay.significanceColor actually paints — a
  # bucket with no colour, or a colour with no bucket, is a legend that filters
  # something other than what the reader can see.
  ALL = [
    PATHOGENIC, LIKELY_PATHOGENIC, CONFLICTING, UNCERTAIN,
    DRUG_RESPONSE, RISK, PROTECTIVE, LIKELY_BENIGN, BENIGN, UNCLASSIFIED
  ].freeze

  # Researchers reviewing candidates do not start from the benign end, so those
  # two are off until asked for. Everything else, including unclassified, is on.
  HIDDEN_BY_DEFAULT = [ BENIGN, LIKELY_BENIGN ].freeze
  DEFAULT           = (ALL - HIDDEN_BY_DEFAULT).freeze

  # The raw value, lower-cased. A LEFT JOIN so a variant with no annotation row
  # still reaches the CASE below and lands in `unclassified`.
  RAW_SQL = <<~SQL.squish.freeze
    lower(coalesce(#{CandidateAnnotationJoin.field("'acmg_classification'")},
                   #{CandidateAnnotationJoin.field("'cnv_classification'")},
                   #{CandidateAnnotationJoin.field("'clinvar_clnsig'")}))
  SQL

  # Order mirrors VariantOverlay.significanceColor exactly, so the bucket a
  # variant is filtered into and the colour it is painted can never disagree.
  #
  # `conflicting` MUST be tested before `pathogenic`: ClinVar writes
  # "Conflicting_classifications_of_pathogenicity", which contains the word and
  # was being filed — and counted, and offered in the legend — as pathogenic.
  # Submitters disagreeing is not a finding of pathogenic, and on this pipeline
  # that is the most consequential thing it could get wrong.
  #
  # `likely_` likewise beats the bare term, for "Benign/Likely_benign".
  BUCKET_SQL = <<~SQL.squish.freeze
    CASE
      WHEN #{RAW_SQL} IS NULL OR #{RAW_SQL} = ''  THEN '#{UNCLASSIFIED}'
      WHEN #{RAW_SQL} LIKE '%conflicting%'        THEN '#{CONFLICTING}'
      WHEN #{RAW_SQL} LIKE '%likely%pathogenic%'  THEN '#{LIKELY_PATHOGENIC}'
      WHEN #{RAW_SQL} LIKE '%pathogenic%'         THEN '#{PATHOGENIC}'
      WHEN #{RAW_SQL} LIKE '%uncertain%'          THEN '#{UNCERTAIN}'
      WHEN #{RAW_SQL} LIKE '%drug%'               THEN '#{DRUG_RESPONSE}'
      WHEN #{RAW_SQL} LIKE '%risk%'
        OR #{RAW_SQL} LIKE '%association%'
        OR #{RAW_SQL} LIKE '%affects%'            THEN '#{RISK}'
      WHEN #{RAW_SQL} LIKE '%protective%'         THEN '#{PROTECTIVE}'
      WHEN #{RAW_SQL} LIKE '%likely%benign%'      THEN '#{LIKELY_BENIGN}'
      WHEN #{RAW_SQL} LIKE '%benign%'             THEN '#{BENIGN}'
      ELSE '#{UNCLASSIFIED}'
    END
  SQL

  # A cached tally is a derived value, and its key must therefore depend on the
  # derivation, not only on the data. Keyed on run.updated_at alone, the seven
  # Conflicting_classifications_of_pathogenicity kept being reported as
  # pathogenic after the fix deployed: the run had not changed, so the old
  # answer was served forever. Digesting the CASE means any change to how a
  # variant is bucketed retires every tally computed under the previous rules,
  # with nothing to remember to bump.
  LOGIC_VERSION = Digest::SHA256.hexdigest(BUCKET_SQL).first(12).freeze

  class << self
    # Parse the wire value. Absent means the default (benign hidden); "all"
    # means every bucket; anything unrecognised is dropped rather than erroring,
    # so a stale bookmark degrades to a narrower view instead of a 500.
    def requested(param)
      return DEFAULT if param.nil?
      return ALL if param.to_s.strip.casecmp?("all")

      chosen = param.to_s.split(",").map { |v| v.strip.downcase }.uniq & ALL
      chosen.presence || DEFAULT
    end

    def apply(scope, run, classes)
      return scope if classes.sort == ALL.sort

      joined(scope, run).where("#{BUCKET_SQL} IN (?)", classes)
    end

    # {bucket => count} over the whole scope, for the legend. Every bucket is
    # present even at zero, so a class the run has none of reads as "none here"
    # rather than vanishing from the control.
    def tally(scope, run)
      counted = joined(scope, run).group(Arel.sql(BUCKET_SQL)).count
      ALL.index_with { |bucket| counted[bucket].to_i }
    end

    private

    # Shared with CandidateRanking, which orders by these same buckets. Both go
    # through CandidateAnnotationJoin so the two joins are one join — see the
    # note there on why a second spelling of the same LEFT JOIN is a query error
    # rather than a redundancy.
    def joined(scope, run)
      CandidateAnnotationJoin.apply(scope, run)
    end
  end
end
