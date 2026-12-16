# Applies ClingenCnvScore to every copy-number call in a run and writes the
# suggested score back into the same payload.
#
# The CNV counterpart to AcmgEvidenceRunAnnotator, and it runs in the same place
# for the same reason: it reads other stages' output rather than a catalog —
# overlap frequencies and dosage regions from the structural source, inheritance
# from the trio derivation — so run earlier it produces valid-looking scores built
# on a fraction of the evidence.
#
# Suggestions for an analyst, never a verdict. The authoritative classification is
# a human's, in `variant_assessments`.
class ClingenCnvRunAnnotator < RunAnnotator
  FIELDS = %w[
    cnv_score cnv_classification cnv_score_sections cnv_score_not_evaluated
    cnv_case_evidence
  ].freeze

  # The field that says the structural source ran. Without it every payload looks
  # like a CNV nobody could find anything about, and the scorer would hand out
  # section 1B — "contains no genes", worth -0.60 — to every allele in the run on
  # evidence never gathered. So the stage refuses rather than scoring.
  REQUIRED_FIELD = "cnv_kind".freeze

  BATCH_SIZE = Integer(ENV.fetch("CNV_SCORE_BATCH_SIZE", 5_000))

  def initialize(run, batch_size: BATCH_SIZE, **options)
    super(run, **options)
    @batch_size = batch_size
  end

  def annotate!
    started = Time.current
    unless run.available_fields.to_a.include?(REQUIRED_FIELD)
      raise PreflightError,
            "run #{run.id} has no #{REQUIRED_FIELD}, so the CNV catalogs were never " \
            "consulted — scoring now would assert section 1B on every allele. Run the " \
            "annotation service with the structural source first."
    end

    retract_run_fields!(FIELDS)
    processed = 0
    scored = 0
    tally = Hash.new(0)
    sections = Hash.new(0)

    each_batch do |records|
      patches = {}
      records.each do |record|
        processed += 1
        score = ClingenCnvScore.assess(record.payload, inheritance: record.run_inheritance, parents: parents,
                                                       family_problem: family_problem)
        # nil means this allele is not a copy-number call. Not a failure: a run is
        # mostly SNVs and they have no ClinGen CNV score, which is different from
        # having one of zero.
        next if score.nil?

        tally[score.classification.to_s] += 1
        score.codes.each { |code| sections[code] += 1 }
        patches[record.allele_id] = score.to_payload
        scored += 1
      end
      writer.merge!(patches)
    end

    publish_available_fields!(FIELDS)
    receipt(
      processed: processed, matched: scored, fields: FIELDS, started: started,
      "storage" => "postgresql:allele_annotations",
      "match_method" => AlleleAnnotation::MATCH_RECIPROCAL_OVERLAP,
      "classifications" => tally,
      "sections" => sections.sort.to_h,
      # Named on the receipt, not only in the payload, so a reader of the run's
      # provenance can see that sections 4 and the partial-overlap branches were
      # never machine-scored without opening an allele.
      "human_sections" => ClingenCnvScore::HUMAN_SECTIONS.values.flat_map(&:keys).uniq.sort
    )
  end

  private

  # Each sequenced parent's affected status, by role: section 5 lowers an
  # inherited call when the parent who transmitted it is unaffected (5B/5C) and
  # cannot when nobody said (5F).
  def parents
    @parents ||= run.samples.where(pedigree_role: %w[mother father]).pluck(:pedigree_role, :affected).to_h
  end

  # The family check's sentence when a declared parent is not the proband's.
  def family_problem
    return @family_problem if defined?(@family_problem)

    @family_problem = FamilyCheck.new(run).parent_problem
  end

  # Same keyset shape as the ACMG annotator: payload and inheritance live in
  # different tables and the scorer needs both on one row. Selected through the
  # model rather than select_all so `payload` arrives as a Hash — a raw result
  # hands jsonb back as a string, which the scorer would read as a payload with no
  # keys, scoring nothing and raising nothing.
  def each_batch
    last_id = 0

    loop do
      records = enrichment_scope(
        AlleleAnnotation
          .select("allele_annotations.allele_id, allele_annotations.payload, " \
                  "run_variants.inheritance AS run_inheritance")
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
