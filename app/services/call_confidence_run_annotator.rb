# Writes each candidate's call-confidence verdict (CallConfidence;
# docs/VARIANT_PIPELINE.md, "Call confidence") into its annotation payload:
# `call_verdict` (solid, check_reads or likely_artifact), which the candidate
# list sorts and filters on, and `call_confidence`, the flags with their reasons
# and the read counts behind them, which the results page shows.
#
# Reads only what this database holds: the calls of the proband and parents, the
# site metrics the ingest kept, the de novo label after the gate, and the
# annotation's GIAB difficult-region flag. Recurrence is counted only when asked
# for (RECURRENCE=owner, or `recurrence: "owner"`), and then only within the
# run owner's other runs, leaving out any that share a sample name with this one
# (a resubmission of the same family is not recurrence).
class CallConfidenceRunAnnotator < RunAnnotator
  FIELDS = %w[call_verdict call_confidence].freeze
  BATCH_SIZE = 5_000
  RECURRENCE_OWNER = "owner".freeze
  ROLES = [ Sample::PROBAND, Sample::MOTHER, Sample::FATHER ].freeze
  DE_NOVO_LABELS = [ RunVariant::DE_NOVO, RunVariant::DE_NOVO_LOW_SUPPORT, RunVariant::DE_NOVO_UNCONFIRMED ].freeze

  def initialize(run, recurrence: ENV["RECURRENCE"], **options)
    super(run, **options)
    @recurrence = recurrence.to_s.strip.downcase.presence
  end

  def annotate!
    started = Time.current
    if @recurrence && @recurrence != RECURRENCE_OWNER
      raise PreflightError, "RECURRENCE=#{@recurrence} is not a scope: the one scope is #{RECURRENCE_OWNER}"
    end
    samples = ROLES.filter_map { |role| run.samples.find_by(pedigree_role: role) }
    raise PreflightError, "run #{run.id} has no proband, so there is no call to judge" if samples.none? { |s| s.pedigree_role == Sample::PROBAND }

    retract_run_fields!(FIELDS)
    other_runs = recurrence_runs
    tally = Hash.new(0)
    processed = 0
    each_batch do |allele_ids|
      patches = judge(allele_ids, samples, other_runs)
      processed += allele_ids.size
      patches.each_value { |patch| tally[patch["call_verdict"]] += 1 }
      writer.merge!(patches) if patches.any?
    end

    publish_available_fields!(FIELDS)
    receipt(processed: processed, matched: tally.values.sum, fields: FIELDS, started: started,
            "storage" => "postgresql:variant_calls", "verdicts" => CallConfidence::VERDICTS.index_with { |v| tally[v] },
            "thresholds" => "slivar v0.3.1 config (reads); GATK hard-filter limits, VQSR, GIAB stratifications v3.6 (site)",
            "recurrence" => other_runs ? { "scope" => RECURRENCE_OWNER, "runs" => other_runs.size } : "not counted")
  end

  private

  def judge(allele_ids, samples, other_runs)
    rows = run.run_variants.joins(:allele).where(allele_id: allele_ids)
              .pluck(:allele_id, :inheritance, :filter_status, :qd, :fs, :mq, :mq_rank_sum, :read_pos_rank_sum,
                     :vqslod, :extra, "alleles.variant_class", "alleles.ref", "alleles.alt", "alleles.chrom_label")
    calls = VariantCall.where(analysis_run_id: run.id, allele_id: allele_ids, sample_id: samples.map(&:id))
                       .pluck(:allele_id, :sample_id, :zygosity, :genotype_quality, :allele_depth_ref,
                              :allele_depth_alt, :depth)
                       .group_by(&:first)
    context = AlleleAnnotation.where(analysis_run_id: run.id, source_key: writer_source_key, allele_id: allele_ids)
                              .pluck(:allele_id, Arel.sql("payload -> 'in_giab_difficult'")).to_h
    recurrence = recurrence_counts(other_runs, rows)
    by_sample = samples.index_by(&:id)

    rows.each_with_object({}) do |(allele_id, inheritance, filter_status, qd, fs, mq, mq_rank, read_pos_rank, vqslod,
                                   extra, variant_class, ref, alt, chrom), patches|
      extra = extra.to_h
      people = Array(calls[allele_id]).filter_map do |_, sample_id, zygosity, gq, depth_ref, depth_alt, depth|
        sample = by_sample[sample_id]
        CallConfidence::Person.new(role: sample.pedigree_role, name: sample.name, sex: sample.sex.to_s.presence,
                                   zygosity: zygosity, gq: gq, ref: depth_ref, alt: depth_alt, depth: depth)
      end
      site = { filter_status: filter_status, qd: qd, fs: fs, mq: mq, mq_rank_sum: mq_rank,
               read_pos_rank_sum: read_pos_rank, vqslod: vqslod, sor: extra["SOR"],
               negative_train_site: extra["NEGATIVE_TRAIN_SITE"] }
      verdict = CallConfidence.judge(variant_class: variant_class, ref: ref, alt: alt, chrom: chrom,
                                     inheritance: inheritance, people: people, site: site,
                                     context: { "in_giab_difficult" => context[allele_id] },
                                     recurrence: other_runs && recurrence.fetch(allele_id, 0))
      next unless verdict

      patches[allele_id] = { "call_verdict" => verdict["verdict"], "call_confidence" => verdict }
    end
  end

  # The owner's other runs, when recurrence was asked for; nil when it was not.
  def recurrence_runs
    return nil unless @recurrence == RECURRENCE_OWNER

    owner = run.job&.user_id
    raise PreflightError, "run #{run.id} has no owner, so recurrence within the owner's runs cannot be counted" if owner.blank?

    names = run.samples.pluck(:name)
    AnalysisRun.joins(:job).where(jobs: { user_id: owner }).where.not(id: run.id)
               .where.not(id: Sample.where(name: names).select(:analysis_run_id))
               .pluck(:id)
  end

  # {allele_id => runs labelling it de novo}, for the de novo rows of this batch.
  def recurrence_counts(other_runs, rows)
    return {} if other_runs.blank?

    de_novo = rows.filter_map { |allele_id, inheritance, *| allele_id if CallConfidence::DE_NOVO.include?(inheritance) }
    return {} if de_novo.empty?

    RunVariant.where(analysis_run_id: other_runs, allele_id: de_novo, inheritance: DE_NOVO_LABELS)
              .group(:allele_id).distinct.count(:analysis_run_id)
  end

  def each_batch
    last_id = 0
    loop do
      ids = enrichment_scope(run.run_variants).where("run_variants.allele_id > ?", last_id)
                                              .order("run_variants.allele_id").limit(BATCH_SIZE)
                                              .pluck("run_variants.allele_id")
      break if ids.empty?

      yield ids
      last_id = ids.last
      break if ids.size < BATCH_SIZE
    end
  end
end
