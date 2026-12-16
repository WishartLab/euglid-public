# What ClinVar says now about a run's candidates, against what it said when the
# run was annotated (docs/VARIANT_PIPELINE.md, "What other runs know").
#
# Each run keeps the ClinVar classification its candidates had at annotation
# (`clinvar_clnsig`, ClinvarRunAnnotator) and the weekly release it read
# (tool_versions["_clinvar"]["release"], as LocalRunAnnotation records it).
# `clinvar_variants` is replaced by each import, so the comparison is one join:
# the run's stored class against today's row for the same allele. A variant
# ClinVar reclassified after the run was annotated (VUS to likely pathogenic,
# or the other way) is the change a reviewer must not miss; Golden Helix sells
# this as reclassification alerts.
#
# Compared over the alleles ClinvarRunAnnotator annotated (the enrichment
# candidates, as there), so "not in ClinVar then" means looked up and absent
# rather than never looked up.
class ClinvarChanges
  LIMIT = 500
  # The kinds a reviewer acts on; "restated" is the same side in other words.
  ACTIONABLE = %w[reclassified new removed].freeze
  # One reading of a ClinVar class, the side a reviewer acts on.
  SIDES = [
    [ /conflicting/i, "conflicting" ],
    [ /pathogenic/i, "pathogenic" ],
    [ /uncertain/i, "uncertain" ],
    [ /benign/i, "benign" ]
  ].freeze

  def self.for(run) = new(run).to_h

  def self.side(significance)
    return "absent" if significance.blank?

    SIDES.find { |pattern, _| significance.match?(pattern) }&.last || "other"
  end

  def initialize(run)
    @run = run
  end

  def to_h
    annotated = Hash(@run.tool_versions.dig("_clinvar", "release"))
    current = ReferenceDataRelease.find_by(source: ClinvarRunAnnotator::RELEASE_SOURCE)
    base = { "annotated_release" => annotated["version"], "current_release" => current&.version }
    unless Array(@run.available_fields).include?("clinvar_clnsig")
      return base.merge("status" => "not_annotated", "reason" => "this run was not annotated with ClinVar")
    end
    return base.merge("status" => "no_release", "reason" => "no ClinVar release is recorded on this host") unless current
    if same_release?(annotated, current)
      return base.merge("status" => "same_release", "changes" => [], "counts" => {})
    end

    changes = rows.map { |row| change(row) }
    base.merge(
      "status" => "compared", "changes" => changes.first(LIMIT), "truncated" => changes.size > LIMIT,
      "counts" => changes.group_by { |c| c["kind"] }.transform_values(&:size)
                         .merge("toward_pathogenic" => changes.count { |c| c["toward"] == "pathogenic" },
                                "toward_benign" => changes.count { |c| c["toward"] == "benign" })
    )
  end

  private

  # Releases are compared by checksum where both have one: a re-import of the
  # same week's file is the same release whatever its version string says.
  def same_release?(annotated, current)
    stored = annotated["sha256"].to_s
    return stored == current.sha256.to_s.first(stored.length) if stored.present? && current.sha256.present?

    annotated["version"].present? && annotated["version"] == current.version
  end

  def rows
    prefixed = ClinvarVariant.limit(1).pick(:chrom).to_s.start_with?("chr")
    join_chrom = prefixed ? "a.chrom_label" : "replace(a.chrom_label, 'chr', '')"
    sql = <<~SQL.squish
      SELECT rv.allele_id, a.chrom_label, a.pos, a.ref, a.alt,
             aa.payload ->> 'clinvar_clnsig' AS was, aa.payload ->> 'clinvar_review_stars' AS was_stars,
             aa.payload ->> 'clinvar_variation_id' AS was_id,
             coalesce(aa.payload ->> 'gene_symbol', aa.payload ->> 'clinvar_gene_symbol') AS gene,
             cv.clinical_significance AS now, cv.review_status AS now_status, cv.variation_id AS now_id,
             rv.first_pass_ordinal IS NOT NULL AS candidate,
             EXISTS (SELECT 1 FROM variant_assessments va
                     WHERE va.allele_id = rv.allele_id AND va.analysis_run_id = rv.analysis_run_id) AS reviewed
      FROM run_variants rv
      JOIN alleles a ON a.id = rv.allele_id
      LEFT JOIN allele_annotations aa
        ON aa.allele_id = rv.allele_id AND aa.analysis_run_id = rv.analysis_run_id AND aa.source_key = ?
      LEFT JOIN clinvar_variants cv
        ON cv.chrom = #{join_chrom} AND cv.pos = a.pos AND cv.ref = a.ref AND cv.alt = a.alt
      WHERE rv.analysis_run_id = ?
        AND rv.id IN (#{RunVariant.where(analysis_run_id: @run.id).enrichment_candidates.select(:id).to_sql})
        AND coalesce(aa.payload ->> 'clinvar_clnsig', '') IS DISTINCT FROM coalesce(cv.clinical_significance, '')
      ORDER BY rv.allele_id
    SQL
    ActiveRecord::Base.connection.select_all(
      ActiveRecord::Base.sanitize_sql_array([ sql, AlleleAnnotation::NATIVE_SOURCE, @run.id ])
    ).to_a
  end

  def kind_of(was_side, now_side)
    return "new" if was_side == "absent"
    return "removed" if now_side == "absent"

    was_side == now_side ? "restated" : "reclassified"
  end

  def change(row)
    was_side = self.class.side(row["was"])
    now_side = self.class.side(row["now"])
    kind = kind_of(was_side, now_side)
    toward = ([ "pathogenic", "benign" ] & [ now_side ]).first if kind == "new" || kind == "reclassified"
    {
      "allele_id" => row["allele_id"].to_i, "chrom" => row["chrom_label"], "pos" => row["pos"].to_i,
      "ref" => row["ref"], "alt" => row["alt"], "gene" => row["gene"],
      "was" => { "classification" => row["was"], "stars" => row["was_stars"]&.to_i, "side" => was_side,
                 "variation_id" => row["was_id"]&.to_i }.compact,
      "now" => { "classification" => row["now"], "stars" => ClinvarVariant.new(review_status: row["now_status"]).review_stars,
                 "side" => now_side, "variation_id" => row["now_id"]&.to_i }.compact,
      "kind" => kind, "toward" => toward, "candidate" => row["candidate"], "reviewed" => row["reviewed"]
    }.compact
  end
end
