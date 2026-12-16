# Give an already-ingested run the fields a later ingester learned to write.
#
# `vaf` and the `info.` namespace are both produced at ingest time, so a run
# loaded before that code existed carries neither — and re-ingesting to get them
# means hours for data already sitting in the table. Both are recoverable:
# variant_calls holds the allele depths the ratio comes from, and
# run_variants.extra holds the INFO hash the namespace exposes.
#
# Two honest limits, both of which make this a backfill rather than a
# reconstruction of what a fresh ingest would produce:
#
#   * **Multi-allelic rows are skipped.** A fresh ingest divides by the summed
#     AD across every ALT; the table keeps only the ref depth and the depth of
#     the one ALT this row is about. Dividing by ref+alt alone would *overstate*
#     VAF on those rows, letting variants clear a `vaf >= 0.25` cut-off they
#     should not. A null there is the honest answer — the measurement is gone.
#
#   * **INFO keys come from the data, not the header.** The ingester lists what
#     the `##INFO` lines declare; the original file may be long gone by now, so
#     this lists what the records actually carry. The difference is a key that
#     was declared and never used, which this correctly omits.
class RunFieldBackfill
  Result = Data.define(:vaf_filled, :vaf_skipped_multiallelic, :fields_added)

  def initialize(run)
    @run = run
  end

  def run!
    Result.new(vaf_filled: backfill_vaf!, vaf_skipped_multiallelic: multiallelic_without_vaf,
               fields_added: republish_fields!)
  end

  private

  def connection = ActiveRecord::Base.connection

  def backfill_vaf!
    connection.update(ApplicationRecord.sanitize_sql_array([ <<~SQL.squish, @run.id ]))
      UPDATE variant_calls vc
      SET vaf = round(
            vc.allele_depth_alt::numeric
            / (COALESCE(vc.allele_depth_ref, 0) + vc.allele_depth_alt), 6)
      FROM run_variants rv
      WHERE rv.analysis_run_id = vc.analysis_run_id
        AND rv.allele_id = vc.allele_id
        AND vc.analysis_run_id = ?
        AND vc.vaf IS NULL
        AND vc.allele_depth_alt IS NOT NULL
        AND rv.multi_allelic = FALSE
        AND COALESCE(vc.allele_depth_ref, 0) + vc.allele_depth_alt > 0
    SQL
  end

  def multiallelic_without_vaf
    connection.select_value(ApplicationRecord.sanitize_sql_array([ <<~SQL.squish, @run.id ])).to_i
      SELECT count(*) FROM variant_calls vc
      JOIN run_variants rv ON rv.analysis_run_id = vc.analysis_run_id
                          AND rv.allele_id = vc.allele_id
      WHERE vc.analysis_run_id = ? AND vc.vaf IS NULL
        AND vc.allele_depth_alt IS NOT NULL AND rv.multi_allelic = TRUE
    SQL
  end

  # Adds what is now derivable without removing anything: a field already
  # published stays published, because some other run may have been filtered on
  # it and availability is a claim about this run's data, not about this code.
  def republish_fields!
    fields = @run.available_fields.dup
    before = fields.size

    fields << "vaf" if any_vaf?
    fields << "allele_depth_ref" if any?("allele_depth_ref")
    fields << "allele_depth_alt" if any?("allele_depth_alt")
    info_keys.each { |key| fields << "#{FilterSetEvaluator::INFO_PREFIX}#{key}" }

    fields = fields.uniq.sort
    @run.update!(available_fields: fields)
    fields.size - before
  end

  def any_vaf?
    VariantCall.where(analysis_run_id: @run.id).where.not(vaf: nil).exists?
  end

  def any?(column)
    VariantCall.where(analysis_run_id: @run.id).where.not(column => nil).exists?
  end

  # Sampled rather than scanned. Distinct jsonb keys over millions of rows is a
  # full scan for an answer the first few thousand records already give: a VCF's
  # INFO vocabulary is fixed by its header, so any record that carries a key at
  # all establishes it. Mapped keys are excluded — they already have a canonical
  # name and publishing both would give one value two names.
  def info_keys
    mapped = VcfTableIngester::INFO_FIELDS.keys.to_set
    connection.select_values(ApplicationRecord.sanitize_sql_array([ <<~SQL.squish, @run.id ]))
      SELECT DISTINCT jsonb_object_keys(extra) FROM (
        SELECT extra FROM run_variants WHERE analysis_run_id = ? LIMIT 20000
      ) sampled
    SQL
      .reject { |key| mapped.include?(key) }
  end
end
