# A run's variants as the browser reads them: the allele, its run-level labels,
# the annotation payload, the reviewer's live call and each sample's genotype.
# The candidate table, the evidence panel and the case reports all read rows
# this shape (Api::AnalysisRunsController#variants, CaseReportContent), so a
# variant reads the same in each.
module VariantRows
  module_function

  # Per-sample calls and the annotation payload are fetched once for the whole page
  # rather than per row — a candidate list is the one place an N+1 would be felt.
  def json(run, rows)
    allele_ids = rows.map(&:allele_id)
    roles = run.samples.pluck(:id, :name, :pedigree_role).to_h { |id, n, r| [ id, [ n, r ] ] }
    calls = VariantCall.where(analysis_run_id: run.id, allele_id: allele_ids)
                       .group_by(&:allele_id)
    payloads = RunPayloads.fetch(run, allele_ids, source_key: payload_source_key(run))
    # The reviewer's own call, where one has been recorded. Fetched for the page
    # rather than per row, and only the live one: a superseded classification on
    # a candidate list would read as the current answer.
    assessments = VariantAssessment.current
                                   .where(analysis_run_id: run.id, allele_id: allele_ids)
                                   .order(:asserted_at).index_by(&:allele_id)
    source_build = run.tool_versions.to_h.dig("_liftover", "source_build")

    rows.map do |rv|
      allele = rv.allele
      payload = payloads[rv.allele_id] || {}
      {
        id: rv.id,
        allele_id: rv.allele_id,
        chrom: allele.chrom_label,
        chromosome_accession: allele.chromosome_accession,
        pos: allele.pos,
        end_pos: allele.end_pos,
        ref: allele.ref,
        alt: allele.alt,
        variant_class: allele.variant_class,
        gene_symbol: payload["gene_symbol"],
        inheritance: rv.inheritance,
        # A compound het's pair shares a group; the status says whether trans is
        # established (RunVariant::COMP_HET_TRANS) or only possible.
        comp_het_group: rv.comp_het_group,
        comp_het_status: rv.comp_het_status,
        first_pass_ordinal: rv.first_pass_ordinal,
        # Which cascade claimed it. With two over one run, an ordinal alone is
        # ambiguous — "pass 1" is the strictest SNV pass and the first CNV pass.
        first_pass_template: rv.first_pass_template,
        filter_status: rv.filter_status,
        qual: rv.qual,
        site_depth: rv.site_depth,
        multi_allelic: rv.multi_allelic,
        # Where the read view opens: the submitter's reads are aligned to the
        # build their file was called on, not to GRCh38.
        source_position: source_position(source_build, rv),
        annotation: payload,
        # Null means nobody has classified this variant — never "no evidence".
        # The suggestion lives in `annotation`; this is the human's answer, and
        # the difference between the two is the whole point of the table.
        assessment: assessment_summary(assessments[rv.allele_id]),
        calls: (calls[rv.allele_id] || []).map { |c| call_json(c, roles) }
      }
    end
  end

  # Enough to badge a row and to name the predecessor when the panel supersedes
  # it. The full record, with its rationale and author, comes from
  # Api::VariantAssessmentsController#index.
  def assessment_summary(assessment)
    return nil unless assessment

    {
      id: assessment.id,
      classification: assessment.classification,
      criteria: assessment.criteria,
      asserted_at: assessment.asserted_at&.iso8601,
      overrides_combination: assessment.overrides_combination?
    }
  end

  # A lifted variant's place in the build the file was called on, from the
  # GRCh37 contig and position BCFtools/liftover writes on each record
  # (`--write-src`, kept in the row's INFO). Nil for a file that was not lifted,
  # and for a row lifted before the position was kept (before 7 December 2026)
  # until `rake variants:backfill_source_positions` fills it in: the read view
  # then says it cannot place the reads rather than guessing.
  def source_position(build, rv)
    return nil unless build

    extra = rv.extra.to_h
    chrom = extra["SRC_CHROM"].presence
    pos = Integer(extra["SRC_POS"].to_s, exception: false)
    return nil unless chrom && pos

    { build: build, chrom: chrom.to_s, pos: pos }
  end

  def call_json(call, roles)
    name, role = roles[call.sample_id]
    {
      sample: name, pedigree_role: role, zygosity: call.zygosity,
      genotype: call.genotype, depth: call.depth, genotype_quality: call.genotype_quality,
      allele_depth_ref: call.allele_depth_ref, allele_depth_alt: call.allele_depth_alt,
      vaf: call.vaf
    }
  end

  def payload_source_key(run)
    run.annotation_provider == AnalysisRun::PROVIDER_NATIVE ? AlleleAnnotation::NATIVE_SOURCE : run.annotation_profile&.key
  end
end
