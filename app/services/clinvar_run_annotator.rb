# ClinVar, joined out of PostgreSQL rather than read from a catalog file.
#
# Every other source in this pipeline is a position-sorted BGZF read through the
# Python service. ClinVar is not: it is 4.4M rows in a table this application
# already owns, so the match is a SQL join and pushing it out of process would buy
# nothing and cost a round trip per batch. RemoteRunAnnotator's shape is mirrored
# here — same writer, same source key, same receipt — so downstream SQL cannot tell
# which side produced a field.
#
# Writes under AlleleAnnotation::NATIVE_SOURCE, not a key of this class's choosing.
# FilterSetEvaluator joins allele_annotations on that key; writing under any other
# would annotate every allele successfully and leave the cascade reading nothing.
class ClinvarRunAnnotator
  include EnrichmentScoped

  class ContigMismatch < StandardError; end

  CLINVAR_SOURCE = "clinvar.vcf.gz (GRCh38 weekly release)".freeze
  RELEASE_SOURCE = "clinvar".freeze

  # Deliberately no bare `gene_symbol`. ConsequenceSource emits that key from
  # ANNOVAR, and AlleleAnnotationWriter merges with jsonb `||` where the incoming
  # patch wins — so emitting it here would overwrite the transcript-aware symbol
  # with ClinVar's, for exactly the ~2% of alleles ClinVar knows about.
  FIELDS = %w[
    clinvar_variation_id clinvar_allele_id clinvar_rs_id clinvar_clnsig
    clinvar_germline_classification clinvar_review_status clinvar_review_stars
    clinvar_gene_symbol clinvar_conditions clinvar_last_evaluated
    clinvar_number_submitters clinvar_molecular_consequence clinvar_origin
    clinvar_rcv_accessions clinvar_scv_ids clinvar_omim_ids
    clinvar_somatic_clinical_impact clinvar_oncogenicity_classification
  ].freeze

  BATCH_SIZE = Integer(ENV.fetch("CLINVAR_ANNOTATE_BATCH", 10_000))

  def initialize(run, batch_size: BATCH_SIZE)
    @run = run
    @batch_size = batch_size
    @writer = AlleleAnnotationWriter.new(run, source_key: AlleleAnnotation::NATIVE_SOURCE,
                                          owns: FIELDS)
  end

  def annotate!
    started = Time.current
    prefix = contig_prefix!
    retract_run_fields!(FIELDS)
    processed = alleles_scope.count
    matched = 0

    each_match_batch(prefix) do |records|
      patches = records.each_with_object({}) do |record, acc|
        acc[record.euglid_allele_id.to_i] = payload(record)
      end
      @writer.merge!(patches)
      matched += patches.size
    end

    publish_available_fields!
    receipt(processed, matched, started)
  end

  private

  attr_reader :run

  def alleles_scope
    enrichment_scope(
      Allele.joins(:run_variants).where(run_variants: { analysis_run_id: @run.id })
    )
  end

  # Which contig convention the loaded table uses, decided by looking rather than
  # by assuming.
  #
  # This is not defensive padding. The previous implementation stripped the `chr`
  # prefix before joining and the loaded table stores `chr22`, so it matched zero
  # rows on every allele while reporting success and declaring all 18 fields
  # available. A contig mismatch cannot raise: it returns an empty join, which is
  # indistinguishable from "this trio has no ClinVar variants" and would let the
  # cascade treat absence of evidence as evidence of absence.
  def contig_prefix!
    sample = ClinvarVariant.limit(1).pick(:chrom)
    raise ContigMismatch, "clinvar_variants is empty" if sample.blank?

    sample.start_with?("chr") ? :prefixed : :bare
  end

  # Keyset on allele id. Only matched rows come back — roughly 2% of a trio — so
  # this walks ~100k rows rather than asking about all 5.3M a batch at a time. The
  # join runs on idx_clinvar_chrom_pos_ref_alt, which is unique, so an allele has
  # at most one ClinVar record and no best-record ranking is needed.
  #
  # Selected through the model rather than select_all so `conditions` (jsonb) and
  # `rcv_accessions`/`scv_ids`/`omim_ids` (varchar[]) arrive as Ruby objects rather
  # than the raw "{a,b}" strings an untyped SQL result would hand back.
  def each_match_batch(prefix)
    join_chrom = prefix == :prefixed ? "a.chrom_label" : "replace(a.chrom_label, 'chr', '')"
    last_id = 0

    loop do
      # enrichment_scope wraps the relation that does the work, not a second one
      # counted beside it. The two used to differ: `processed` came from
      # alleles_scope, which was scoped, while this join was not — so the stage
      # annotated every allele in the run and reported it as "7 matched of 0".
      # The scoping commit's own stated purpose was never reached for ClinVar.
      #
      # The join aliases run_variants under its own name rather than `rv` because
      # RunVariant.enrichment_candidates is raw SQL naming that table, and one
      # definition of "worth enriching" shared by every stage is the point of the
      # module.
      records = enrichment_scope(
        ClinvarVariant
          .select("clinvar_variants.*, a.id AS euglid_allele_id")
          .joins(sanitize(<<~SQL, @run.id))
            JOIN alleles a
              ON clinvar_variants.chrom = #{join_chrom}
             AND clinvar_variants.pos = a.pos
             AND clinvar_variants.ref = a.ref
             AND clinvar_variants.alt = a.alt
            JOIN run_variants ON run_variants.allele_id = a.id
                             AND run_variants.analysis_run_id = ?
          SQL
      ).where("a.id > ?", last_id)
       .order(Arel.sql("a.id"))
       .limit(@batch_size)
       .to_a
      break if records.empty?

      yield records
      # to_i explicitly: euglid_allele_id is a computed select, not a column of
      # this model, so its cast depends on the adapter recognising the OID. A
      # String here would key the patch hash by string and compare `a.id > 'nnn'`.
      last_id = records.last.euglid_allele_id.to_i
      break if records.size < @batch_size
    end
  end

  def sanitize(sql, *args)
    ActiveRecord::Base.sanitize_sql_array([ sql, *args ])
  end

  def payload(record)
    {
      "clinvar_variation_id" => record.variation_id,
      "clinvar_allele_id" => record.allele_id,
      "clinvar_rs_id" => nullable(record.rs_id),
      "clinvar_clnsig" => record.clinical_significance,
      "clinvar_germline_classification" => nullable(record.germline_classification),
      "clinvar_review_status" => nullable(record.review_status),
      "clinvar_review_stars" => record.review_stars,
      "clinvar_gene_symbol" => nullable(record.gene_symbol),
      "clinvar_conditions" => record.conditions.presence,
      "clinvar_last_evaluated" => record.last_evaluated&.iso8601,
      "clinvar_number_submitters" => record.number_submitters,
      "clinvar_molecular_consequence" => nullable(record.molecular_consequence),
      "clinvar_origin" => nullable(record.origin),
      "clinvar_rcv_accessions" => record.rcv_accessions.presence,
      "clinvar_scv_ids" => record.scv_ids.presence,
      "clinvar_omim_ids" => record.omim_ids.presence,
      "clinvar_somatic_clinical_impact" => nullable(record.somatic_clinical_impact),
      "clinvar_oncogenicity_classification" => nullable(record.oncogenicity_classification)
    }.compact
  end

  def nullable(value)
    return nil if value.nil?

    string = value.to_s
    string.blank? || %w[. NA NaN].include?(string) ? nil : value
  end

  # available_fields is a varchar[] written once at ingest. A field the cascade
  # cannot see there is reported NOT EVALUATED no matter how many rows this wrote.
  def publish_available_fields!
    run = AnalysisRun.find(@run.id)
    run.update!(available_fields: (run.available_fields.to_a + FIELDS).uniq.sort)
    @run.reload
  end

  def receipt(processed, matched, started)
    {
      "status" => "complete",
      "completed_at" => Time.current.utc.iso8601,
      "alleles_processed" => processed,
      "alleles_matched" => matched,
      "batch_size" => @batch_size,
      "seconds" => (Time.current - started).round(1),
      "fields" => FIELDS,
      "storage" => "postgresql:clinvar_variants",
      "loaded_from" => CLINVAR_SOURCE,
      # The weekly release `clinvar:import` read from the VCF's own `##fileDate`
      # (X4). The constant above names the file, never which week it was.
      "release" => ReferenceDataRelease.stamp(RELEASE_SOURCE).values.first,
      "records" => ClinvarVariant.count,
      "match_method" => AlleleAnnotation::MATCH_EXACT_NORMALIZED
    }
  end
end
