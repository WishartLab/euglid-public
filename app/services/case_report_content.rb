# What a case report says, built from the run when a version is submitted and
# frozen into it (CaseReportVersion#submit!; docs/VARIANT_PIPELINE.md, "Case
# reports"). Written for research collaborators: each finding with the
# reviewer's classification and reasoning beside EUGLID's suggestion and the
# evidence behind both, the "Is this the cause?" points, how the run was made,
# and what it could not assess.
#
# Rows come from VariantRows and the points from the evidence panel's own code
# (CauseSummaryRunner), so a variant reads in the report as it did on screen.
class CaseReportContent
  SCHEMA = 1
  RESEARCH_USE = "For research use only. This report records what reviewers concluded from EUGLID's " \
                 "annotation of the submitted files, for research collaborators. It is not a clinical " \
                 "report: a finding must be confirmed in an accredited clinical laboratory before it " \
                 "informs any clinical decision.".freeze

  # The payload fields a finding carries into the report.
  FIELDS = %w[
    gene_symbol vep_consequence vep_hgvsc vep_hgvsp vep_transcript vep_mane_select vep_exon effect typeseq
    gnomad_exome_all gnomad_genome_all gnomad_exome_af_grpmax gnomad_genome_af_grpmax
    gnomad_exome_faf95_max gnomad_genome_faf95_max gnomad_exome_nhomalt gnomad_genome_nhomalt
    gnomad_exome_filter gnomad_genome_filter internal_carrier_count internal_cohort_size
    clinvar_clnsig clinvar_review_status clinvar_review_stars clinvar_variation_id clinvar_conditions
    revel_score cadd_phred alphamissense_pred spliceai_ds_max
    acmg_classification acmg_criteria acmg_evidence acmg_specification
    cnv_kind cnv_length cnv_classification cnv_score cnv_gene_symbols
    annotsv_sv_type annotsv_breakend annotsv_class annotsv_acmg_class annotsv_genes annotsv_gene_count
    str_status str_locus str_disease str_repeat_units str_normal_max str_pathologic_min
    exomiser_rank exomiser_score exomiser_phenotype_score exomiser_moi exomiser_disease exomiser_acmg_classification
    phenotype_match
  ].freeze

  # What the stage receipts say about the tool and data each read.
  RECEIPT_KEYS = %w[tool version release hg38_data phenotype_data].freeze
  NOT_LOOKED_FOR = "Secondary findings (ACMG SF) were not looked for: EUGLID does not offer them.".freeze
  STRUCTURAL_NOTE = "Insertions, inversions and breakends are not classified: no published scorer " \
                    "classifies them, and AnnotSV ranks deletions and duplications only.".freeze

  def self.build(version) = new(version).build

  def initialize(version, cause_summary: CauseSummaryRunner)
    @version = version
    @report = version.case_report
    @run = @report.analysis_run
    @cause_summary = cause_summary
  end

  def build
    ids = (@version.finding_allele_ids + @version.other_allele_ids).uniq
    rows = rows_for(ids)
    leading = LeadingCandidates.for(@run)
    summaries, summary_error = @cause_summary.call(rows: rows.values, run: summary_run, leading: leading)
    assessments = assessments_for(ids)
    changes = ClinvarChanges.for(@run)
    change_for = Array(changes["changes"]).index_by { |change| change["allele_id"] }
    finding = ->(id) { finding(rows[id], assessments[id], summaries[id], change_for[id]) if rows[id] }

    {
      "schema" => SCHEMA, "built_at" => Time.current.utc.iso8601, "research_use" => RESEARCH_USE,
      "report" => report_json,
      "run" => run_json,
      "findings" => @version.finding_allele_ids.filter_map(&finding),
      "other_findings" => @version.other_allele_ids.filter_map(&finding),
      "cause_summary_unavailable" => summary_error,
      "homozygosity" => homozygosity_json,
      "methods" => methods_json,
      "limitations" => limitations_json(changes)
    }.compact
  end

  private

  def rows_for(ids)
    records = @run.run_variants.where(allele_id: ids).includes(:allele).to_a
    VariantRows.json(@run, records).to_h { |row| [ row[:allele_id], row.deep_stringify_keys ] }
  end

  # What causeSummary reads of the run: who is in the family, and the regions of
  # homozygosity and UPD.
  def summary_run
    { "samples" => samples_json, "tool_versions" => @run.tool_versions.slice("_homozygosity") }
  end

  def assessments_for(ids)
    current = VariantAssessment.current.where(analysis_run_id: @run.id, allele_id: ids).order(:asserted_at)
    authors = User.where(id: current.map(&:author_user_id)).pluck(:id, :email).to_h { |id, email| [ id.to_s, email ] }
    current.index_by(&:allele_id).transform_values do |a|
      { "classification" => a.classification, "criteria" => a.criteria, "condition" => a.condition,
        "inheritance_asserted" => a.inheritance_asserted, "rationale" => a.rationale,
        "author" => authors[a.author_user_id.to_s], "asserted_at" => a.asserted_at&.utc&.iso8601,
        "combined_classification" => VariantAssessment::FROM_COMBINER[a.combined.classification],
        "overrides_combination" => a.overrides_combination? }.compact
    end
  end

  def finding(row, assessment, summary, change)
    annotation = row["annotation"].to_h
    {
      "allele_id" => row["allele_id"], "gene" => annotation["gene_symbol"] || annotation["cnv_gene_symbols"],
      "chrom" => row["chrom"], "pos" => row["pos"], "end_pos" => row["end_pos"], "ref" => row["ref"], "alt" => row["alt"],
      "variant_class" => row["variant_class"], "inheritance" => row["inheritance"],
      "comp_het" => row["comp_het_group"] && { "group" => row["comp_het_group"], "status" => row["comp_het_status"] },
      "calls" => Array(row["calls"]).map { |call| call.slice("sample", "pedigree_role", "zygosity", "genotype", "depth", "genotype_quality", "vaf") },
      "annotation" => annotation.slice(*FIELDS),
      "assessment" => assessment,
      "cause_summary" => summary,
      "clinvar_change" => change && change.slice("kind", "was", "now")
    }.compact
  end

  def report_json
    users = user_emails([ @version.drafted_by_user_id ] + @report.approved_versions.flat_map { |v| [ v.drafted_by_user_id, v.approved_by_user_id ] })
    {
      "id" => @report.id, "version" => @version.number, "stage" => @version.stage,
      "amendment_reason" => @version.amendment_reason, "conclusion" => @version.conclusion,
      "drafted_by" => users[@version.drafted_by_user_id.to_s],
      "previous" => @report.approved_versions.reject { |v| v.id == @version.id }.map do |v|
        { "version" => v.number, "stage" => v.stage, "approved_at" => v.approved_at&.utc&.iso8601,
          "drafted_by" => users[v.drafted_by_user_id.to_s], "approved_by" => users[v.approved_by_user_id.to_s],
          "amendment_reason" => v.amendment_reason }.compact
      end
    }.compact
  end

  def run_json
    terms = @run.phenotype_terms.to_a
    names = ReferenceTerm.where(ontology: PhenotypeMatch::ONTOLOGY, term_id: terms).pluck(:term_id, :name).to_h
    {
      "id" => @run.id, "job_id" => @run.job&.job_id, "created_at" => @run.created_at&.utc&.iso8601,
      "study_design" => @run.study_design, "assembly_accession" => @run.assembly_accession,
      "variant_caller" => @run.variant_caller, "joint_called" => @run.joint_called,
      "samples" => samples_json,
      "phenotype" => terms.map { |id| { "term_id" => id, "name" => names[id] }.compact },
      "counts" => { "variants" => @run.run_variants.count, "candidates" => @run.run_variants.surfaced.count },
      "passes" => @run.analysis_passes.includes(:filter_set).map { |pass| pass.filter_set&.name }.compact.uniq
    }.compact
  end

  def samples_json
    @run.samples.order(:ordinal).map do |s|
      { "name" => s.name, "pedigree_role" => s.pedigree_role, "sex" => s.sex, "affected" => s.affected,
        "family_id" => s.family_id }.compact
    end
  end

  def homozygosity_json
    receipt = @run.tool_versions["_homozygosity"]
    return nil unless receipt.is_a?(Hash) && receipt["status"] == "complete"

    { "roh" => receipt.dig("roh", "summary"), "upd" => Array(receipt.dig("upd", "regions")),
      "upd_skipped" => receipt.dig("upd", "skipped") }.compact
  end

  def methods_json
    stages = @run.tool_versions.to_h.filter_map do |key, receipt|
      next unless receipt.is_a?(Hash)

      { "stage" => key.delete_prefix("_"), "status" => receipt["status"] || "complete",
        "detail" => receipt_detail(receipt) }.compact
    end
    {
      "pipeline_version" => @run.pipeline_version, "stages" => stages,
      "catalogs" => CatalogSnapshot.for(@run).slice("releases", "annotation_sources")
    }.compact
  end

  # "Exomiser 15.1.0 · hg38 2602" from a receipt, one level of nesting deep.
  def receipt_detail(receipt)
    parts = RECEIPT_KEYS.filter_map { |key| receipt[key].is_a?(String) ? receipt[key] : nil }
    receipt.each_value do |value|
      next unless value.is_a?(Hash)

      parts.concat(RECEIPT_KEYS.filter_map { |key| value[key].is_a?(String) ? value[key] : nil })
    end
    release = receipt["release"]
    parts << "release #{release['version']}" if release.is_a?(Hash) && release["version"]
    parts.uniq.join(" · ").presence
  end

  def limitations_json(changes)
    not_run = @run.tool_versions.to_h.filter_map do |key, receipt|
      next unless receipt.is_a?(Hash) && %w[skipped failed].include?(receipt["status"])

      { "stage" => key.delete_prefix("_"), "status" => receipt["status"], "reason" => receipt["reason"] }.compact
    end
    actionable = Array(changes["changes"]).count { |c| ClinvarChanges::ACTIONABLE.include?(c["kind"]) } if changes["status"] == "compared"
    {
      "stages_not_run" => not_run,
      "criteria_not_computed" => AcmgEvidence::UNCOMPUTABLE,
      "structural" => STRUCTURAL_NOTE,
      "secondary_findings" => NOT_LOOKED_FOR,
      "clinvar_changes" => (actionable.to_i.positive? ? { "count" => actionable, "annotated_release" => changes["annotated_release"],
                                                           "current_release" => changes["current_release"] } : nil)
    }.compact
  end

  def user_emails(ids)
    User.where(id: ids.compact.uniq).pluck(:id, :email).to_h { |id, email| [ id.to_s, email ] }
  end
end
