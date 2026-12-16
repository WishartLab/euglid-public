# Applies AcmgEvidence to every annotated allele in a run and writes the
# suggested criteria back into the same payload.
#
# This is the last annotation stage, and the only one that reads other stages'
# output rather than a catalog: frequency from gnomAD, predictors and conservation
# from dbNSFP, consequence from ANNOVAR, assertions from ClinVar, dosage and
# constraint from the gene-evidence tables, and inheritance from the trio
# derivation. It must therefore run after all of them; run earlier, it produces
# valid-looking assessments built on a fraction of the evidence.
#
# The criteria it writes are suggestions for an analyst, never a verdict. The
# authoritative classification is a human's, recorded in `variant_assessments`
# with an author and a rationale. Keeping the two in different tables is
# deliberate: nothing can mistake the machine's arithmetic for a curated call.
class AcmgEvidenceRunAnnotator < RunAnnotator
  FIELDS = %w[
    acmg_classification acmg_criteria acmg_evidence acmg_not_evaluated
    acmg_clinvar_comparison acmg_specification
  ].freeze

  # Whether a source ran at all is a property of the run, not of an allele. An
  # allele with no gnomad_* keys is "absent from gnomAD" only if these fields were
  # published; otherwise it is "never looked up", and PM2 must not fire. The same
  # holds for the repeat tracks and BP3: a missing repeat flag means "not in a
  # repeat" only once the context source has actually been consulted.
  FREQUENCY_FIELDS = %w[gnomad_exome_all gnomad_genome_all].freeze
  CONTEXT_FIELDS = %w[
    low_complexity_region in_repeat_masker in_simple_repeat in_segmental_duplication
  ].freeze

  BATCH_SIZE = Integer(ENV.fetch("ACMG_BATCH_SIZE", 5_000))

  def initialize(run, thresholds: {}, batch_size: BATCH_SIZE, **options)
    super(run, **options)
    @thresholds = thresholds
    @batch_size = batch_size
  end

  def annotate!
    started = Time.current
    retract_run_fields!(FIELDS)
    available = run.available_fields.to_set
    frequency_evaluated = FREQUENCY_FIELDS.any? { |field| available.include?(field) }
    context_evaluated = CONTEXT_FIELDS.any? { |field| available.include?(field) }
    evaluated = {}
    evaluated["gnomad_frequency_evaluated"] = true if frequency_evaluated
    evaluated["context_evaluated"] = true if context_evaluated
    # SpliceAI writes nothing for an allele it has no score for, so "looked up,
    # nothing there" is told from "never looked up" by the run, as for gnomAD.
    evaluated["spliceai_evaluated"] = true if available.include?("spliceai_ds_max")
    processed = 0
    assessed = 0
    tally = Hash.new(0)
    criteria_tally = Hash.new(0)
    declined = 0
    intragenic = 0
    unmappable = 0

    # The second variant of a recessive pair, its phase, and who in the family is
    # affected and carries it: PM3, BP2, PP1 and BS4 read this (RunFamily).
    family = RunFamily.new(run)
    # ClinGen expert panels' rules for their genes (ClingenSpecification); empty
    # where `load_knowledge SOURCES=clingen_cspec` has not run, which the receipt says.
    specifications = ClingenSpecificationIndex.load
    specified = 0
    panel_changes = Hash.new(0)
    each_batch do |records|
      patches = {}
      contexts = family.contexts_for(records)
      records.each do |record|
        processed += 1
        payload = evaluated.empty? ? record.payload : record.payload.merge(evaluated)

        assessment = AcmgEvidence.assess(
          payload, inheritance: record.run_inheritance, thresholds: @thresholds,
          family: contexts[record.allele_id], specification: specifications.for(payload["gene_symbol"])
        )
        if (applied = assessment.specification)
          specified += 1
          Array(applied["changes"]).each { |change| panel_changes["#{change['code']} #{change['action']}"] += 1 }
          Array(applied["cut_offs"]&.keys).each { |code| panel_changes["#{code} panel cut-off"] += 1 }
        end
        # A declined assessment is not a classification. Counting it reported
        # "11 uncertain significance" for a stage that assessed nothing, which is
        # what the first real CNV run printed.
        unmappable += 1 if assessment.pm2_unmappable?

        if assessment.declined?
          declined += 1
        elsif payload["cnv_kind"].present?
          intragenic += 1
        end

        # A variant with no criteria at all is uncertain by default, which is true
        # but says nothing. Writing it would put four keys on every allele in the
        # run for no gain, so only assessments carrying evidence are stored — and
        # a decline, which carries the reason and, through the retraction below,
        # removes criteria a previous run asserted before the refusal existed.
        next if assessment.all_codes.empty? && !assessment.declined?

        # Tallied *after* the skip, so the receipt counts what was written. Before
        # it, the run that withheld PM2 on 41 unmappable alleles still reported
        # "uncertain_significance 44" beside "acmg 4 matched of 77" — every allele
        # the stage walked past, classified uncertain by default and counted.
        unless assessment.declined?
          tally[assessment.classification.to_s] += 1
          assessment.all_codes.each { |code| criteria_tally[code] += 1 }
        end

        patches[record.allele_id] = assessment.to_payload
        # Written, but not matched. The decline exists so the retraction can strip
        # criteria an earlier run asserted; counting it as a match reported
        # "11 matched of 11" for a stage that assessed nothing.
        assessed += 1 unless assessment.declined?
      end
      writer.merge!(patches)
    end

    publish_available_fields!(FIELDS)
    receipt(
      processed: processed, matched: assessed, fields: FIELDS, started: started,
      "storage" => "postgresql:allele_annotations",
      "classifications" => tally,
      # Copy-number calls, which ClingenCnvScore scores instead. Named rather than
      # folded into the classifications, which would misreport them as assessed.
      "declined_copy_number" => declined,
      # Copy-number calls with both ends inside one gene, which ClinGen's own
      # standard (2E/2I) sends to this framework, and which ClingenCnvScore
      # therefore leaves alone.
      "intragenic_copy_number" => intragenic,
      # Named because withholding PM2 removes the allele from the shortlist
      # entirely — PM2 is often its only criterion — and a candidate list that
      # shrinks by 39 should say why rather than just be shorter.
      "pm2_withheld_unmappable" => unmappable,
      "criteria" => criteria_tally.sort_by { |code, count| [ -count, code ] }.to_h,
      "frequency_evaluated" => frequency_evaluated,
      "family" => family.receipt,
      "specifications" => specifications.empty? ? { "loaded" => false, "reason" => "no ClinGen specifications loaded (rake annotations:fetch_cspec, then load_knowledge SOURCES=clingen_cspec)" }
                                               : { "loaded" => true, "genes" => specifications.size, "release" => specifications.release,
                                                   "alleles" => specified, "effects" => panel_changes.sort.to_h },
      "context_evaluated" => context_evaluated,
      "thresholds" => AcmgEvidence::DEFAULTS.merge(@thresholds.to_h.symbolize_keys)
                                            .transform_keys(&:to_s)
    )
  end

  private

  # Keyset on allele_id rather than find_in_batches, because the payload and the
  # inheritance call live in different tables and this needs them on one row. The
  # join is on run_variants' unique (analysis_run_id, allele_id) index.
  #
  # Selected through the model rather than select_all so `payload` arrives as a
  # Hash. A raw result hands jsonb back as the string "{...}", which every rule
  # here would then read as a payload with no keys — no criterion would fire and
  # nothing would raise.
  def each_batch
    last_id = 0

    loop do
      records = enrichment_scope(
        AlleleAnnotation
          .select("allele_annotations.allele_id, allele_annotations.payload, " \
                  "run_variants.inheritance AS run_inheritance, " \
                  "run_variants.comp_het_group AS run_comp_het_group")
          .joins(sanitize("JOIN run_variants ON run_variants.allele_id = allele_annotations.allele_id " \
                          "AND run_variants.analysis_run_id = allele_annotations.analysis_run_id"))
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

  def sanitize(sql, *args) = ActiveRecord::Base.sanitize_sql_array([ sql, *args ])
end
