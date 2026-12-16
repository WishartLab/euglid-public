# Writes each candidate's frequency in this pipeline's own accumulated runs (E8).
#
# The cold start is the normal state and is handled honestly: a host with fewer
# than a handful of runs refuses the stage rather than reporting every variant as
# absent from a cohort that does not exist. `available_fields` then leaves the
# field out, and a cascade naming it reports NOT EVALUATED — which is the
# difference between "no other sample carries this" and "there are no other
# samples".
class InternalFrequencyRunAnnotator < RunAnnotator
  FIELDS = %w[internal_carrier_count internal_cohort_size internal_frequency].freeze
  BATCH_SIZE = Integer(ENV.fetch("INTERNAL_FREQUENCY_BATCH_SIZE", 5_000))

  def initialize(run, batch_size: BATCH_SIZE, **options)
    super(run, **options)
    @batch_size = batch_size
  end

  def annotate!
    started = Time.current
    cohort = InternalCohortFrequency.new(run)
    raise PreflightError, cohort.refusal unless cohort.usable?

    retract_run_fields!(FIELDS)
    processed = 0
    seen = 0
    size = cohort.cohort_size

    each_batch do |records|
      counts = cohort.counts_for(records.map(&:allele_id))
      patches = records.to_h do |record|
        processed += 1
        carriers = counts.fetch(record.allele_id, 0)
        seen += 1 if carriers.positive?
        [ record.allele_id, {
          "internal_carrier_count" => carriers,
          "internal_cohort_size" => size,
          # A rate, so a predicate can be written once and mean the same thing as
          # the cohort grows. Zero is a real answer here — the cohort was
          # consulted and nobody else carries it.
          "internal_frequency" => (carriers.to_f / size).round(6)
        } ]
      end
      writer.merge!(patches)
    end

    publish_available_fields!(FIELDS)
    receipt(
      processed: processed, matched: seen, fields: FIELDS, started: started,
      "storage" => "postgresql:variant_calls",
      "cohort_samples" => size,
      # Deliberately the only shape this stage will ever report. See
      # InternalCohortFrequency for why there is no per-run breakdown.
      "disclosure" => "aggregate counts only; carrying runs and samples are never listed"
    )
  end

  private

  def each_batch
    last_id = 0

    loop do
      records = enrichment_scope(
        AlleleAnnotation
          .select("allele_annotations.allele_id")
          .joins("JOIN run_variants ON run_variants.allele_id = allele_annotations.allele_id " \
                 "AND run_variants.analysis_run_id = allele_annotations.analysis_run_id")
          .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
      ).where("allele_annotations.allele_id > ?", last_id)
       .order(:allele_id)
       .limit(@batch_size)
       .to_a
      break if records.empty?

      yield records
      last_id = records.last.allele_id
      break if records.size < @batch_size
    end
  end
end
