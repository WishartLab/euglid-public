# Base for the annotation stages that run *inside* Rails.
#
# Those are exactly the stages whose source is PostgreSQL: ClinVar and its
# citation/submission/conflict evidence, and the gene-level knowledge loaded from
# HPO, MONDO, GenCC, ClinGen, G2P and CGD. They are SQL joins against tables this
# application already owns, so pushing them out of process would buy nothing and
# cost a database driver.
#
# Every stage backed by a file on disk — gnomAD, dbNSFP, dbSNP, pExt, UCSC
# context, structural catalogs, ANNOVAR — lives in the Python annotation service
# instead. That is why this class has no subprocess, tabix or targets-file
# machinery: reading catalogs is not Ruby's job any more. The orchestrator merges
# both sources of payload through the same AlleleAnnotationWriter, so downstream
# SQL cannot tell which side produced a field.
class RunAnnotator
  include EnrichmentScoped

  class Error < StandardError; end
  class PreflightError < Error; end
  class StageError < Error; end

  ALLELE_BATCH_SIZE = ENV.fetch("VARIANT_ANNOTATION_BATCH_SIZE", "25000").to_i.clamp(1_000, 100_000)

  attr_reader :run

  # vcf_path and work_dir are accepted and ignored so that the orchestrator can
  # build every stage — Ruby-side or service-backed — through one uniform call.
  def initialize(run, vcf_path: nil, work_dir: nil, **)
    @run = run
    @vcf_path = vcf_path
    @work_dir = work_dir
  end

  # Returns the receipt recorded onto analysis_runs.tool_versions: what ran, over
  # how many alleles, how many matched, and where the data came from. Same shape
  # as ClinvarRunAnnotator's and RemoteRunAnnotator's, so the results page and the
  # rake tasks read one format regardless of which side produced the payload.
  def annotate!
    raise NotImplementedError, "#{self.class} must implement #annotate!"
  end

  private

  # available_fields is a varchar[] on the run, and it is what FilterSetEvaluator
  # consults to decide whether a predicate can be answered at all. A stage that
  # writes payload but never publishes here has its fields reported NOT EVALUATED
  # no matter how many rows it wrote — the failure is silent and looks like the
  # filter simply matching nothing.
  def publish_available_fields!(fields)
    record = AnalysisRun.find(run.id)
    record.update!(available_fields: (record.available_fields.to_a + fields).uniq.sort)
    run.reload
    fields
  end

  def receipt(processed:, matched:, fields:, started:, **extra)
    {
      "status" => "complete",
      "completed_at" => Time.current.utc.iso8601,
      "alleles_processed" => processed,
      "alleles_matched" => matched,
      "seconds" => (Time.current - started).round(1),
      "fields" => fields,
      "match_method" => AlleleAnnotation::MATCH_EXACT_NORMALIZED
    }.merge(extra)
  end

  # Declares the stage's own fields so that re-running retracts what it no longer
  # asserts. A subclass with no FIELDS owns nothing and merges as before.
  def writer
    @writer ||= AlleleAnnotationWriter.new(
      run, owns: self.class.const_defined?(:FIELDS) ? self.class::FIELDS : nil
    )
  end

  def alleles
    run.alleles.select(:id, :chrom_label, :chromosome_accession, :pos, :end_pos, :ref, :alt, :variant_class)
  end

  def canonical_chrom(chrom)
    Grch38Contigs.canonical_label(chrom) || chrom.to_s.sub(/\Achr/i, "").then { |value| "chr#{value}" }
  end

  def nullable(value)
    value.nil? || value == "" || value == "." || value == "NA" || value == "NaN" ? nil : value
  end

  def integer(value)
    value = nullable(value)
    value && Integer(value, exception: false)
  end

  def float(value)
    value = nullable(value)
    value && Float(value, exception: false)
  end

  # Accumulates a per-allele patch, dropping nils so an absent value never
  # overwrites a present one from another stage.
  def merge_patch!(patches, allele_id, values)
    clean = values.each_with_object({}) { |(key, value), out| out[key] = value unless value.nil? }
    return if clean.empty?
    patches[allele_id] ||= {}
    patches[allele_id].merge!(clean)
  end
end
