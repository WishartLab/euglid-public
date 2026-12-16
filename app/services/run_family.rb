# What the family says about each candidate, for the four ACMG criteria that read
# it (AcmgEvidence#pm3, #bp2, #pp1, #bs4; docs/VARIANT_PIPELINE.md, "The family").
#
# - partners: the other variants of its compound-het pair (CompoundHetDeriver),
#   with the pair's phase status and ClinVar's call on each partner.
# - cis_pathogenic: candidates of the same gene inherited from the same parent
#   that ClinVar calls pathogenic or likely pathogenic, which puts them on the
#   same copy as this one.
# - relatives: the affected relatives other than the proband, by whether each is
#   called carrying it, called reference with depth and quality enough to count
#   (the bar InheritanceDeriver asks of a parent), or neither.
# - parentage: the family check's verdict (FamilyCheck#context), the parents and
#   relatives the genotypes do not bear out as declared, or absent when it holds.
#
# Built once per run and asked per batch, so a partner or a cis variant in
# another batch is still found.
class RunFamily
  PARENTAL = [ RunVariant::MATERNAL, RunVariant::PATERNAL ].freeze
  PARENT_NAME = { RunVariant::MATERNAL => "mother", RunVariant::PATERNAL => "father" }.freeze
  CARRIES = [ VariantCall::HET, VariantCall::HOM_ALT, VariantCall::HEMI ].freeze

  def initialize(run, min_depth: InheritanceDeriver::DEFAULT_MIN_PARENT_DEPTH,
                 min_gq: InheritanceDeriver::DEFAULT_MIN_PARENT_GQ)
    @run = run
    @min_depth = min_depth
    @min_gq = min_gq
    samples = run.samples.to_a
    proband = samples.find { |sample| sample.pedigree_role == Sample::PROBAND }
    @affected = samples.select { |sample| sample.affected == true && sample != proband }
    @parentage = FamilyCheck.new(run).context
  end

  # { allele_id => family context } for records carrying allele_id and
  # run_comp_het_group (AcmgEvidenceRunAnnotator#each_batch).
  def contexts_for(records)
    ids = records.map(&:allele_id)
    partners = partners_for(records)
    calls = relative_calls(ids)
    records.to_h do |record|
      [ record.allele_id, {
        "partners" => partners.fetch(record.allele_id, []),
        "cis_pathogenic" => cis_pathogenic.fetch(record.allele_id, []),
        "relatives" => relatives_for(calls.fetch(record.allele_id, {})),
        # The family check's verdict, the same for every allele of the run.
        "parentage" => @parentage
      }.compact ]
    end
  end

  def receipt
    { "affected_relatives" => @affected.map(&:name), "min_depth" => @min_depth, "min_gq" => @min_gq,
      "family_check" => @parentage }.compact
  end

  private

  def partners_for(records)
    groups = records.filter_map { |record| record.try(:run_comp_het_group) }.uniq
    return {} if groups.empty?

    members = @run.run_variants.where(comp_het_group: groups).pluck(:allele_id, :comp_het_group, :comp_het_status)
    payloads = RunPayloads.fetch(@run, members.map(&:first), source_key: AlleleAnnotation::NATIVE_SOURCE)
    by_group = members.group_by { |_, group, _| group }
    records.each_with_object({}) do |record, out|
      group = record.try(:run_comp_het_group) or next
      out[record.allele_id] = by_group.fetch(group, []).reject { |allele_id, *| allele_id == record.allele_id }
                                      .map do |allele_id, _, status|
        payload = payloads[allele_id] || {}
        { "allele_id" => allele_id, "status" => status, "gene" => payload["gene_symbol"] }.merge(clinvar(payload))
      end
    end
  end

  # allele_id => same-gene, same-parent candidates ClinVar calls pathogenic. One
  # query for the run, over the candidates the cascade surfaced with a parental
  # origin; read once and kept.
  def cis_pathogenic
    @cis_pathogenic ||= begin
      rows = CandidateAnnotationJoin.apply(@run.run_variants.merge(RunVariant.enrichment_candidates)
                                               .where(inheritance: PARENTAL), @run)
                                    .pluck(Arel.sql("run_variants.allele_id"), Arel.sql("run_variants.inheritance"),
                                           Arel.sql(field("gene_symbol")), Arel.sql(field("clinvar_germline_classification")),
                                           Arel.sql(field("clinvar_clnsig")), Arel.sql(field("clinvar_review_stars")))
      by_origin = rows.group_by { |_, inheritance, gene, *| [ gene, inheritance ] }
      rows.each_with_object({}) do |(allele_id, inheritance, gene, *), out|
        next if gene.blank?

        others = by_origin[[ gene, inheritance ]].reject { |other_id, *| other_id == allele_id }.filter_map do |other_id, _, _, germline, clnsig, stars|
          significance = germline.presence || clnsig.presence
          next unless significance.to_s.downcase.include?("pathogenic")

          { "allele_id" => other_id, "gene" => gene, "clinvar" => significance, "stars" => stars.to_i,
            "parent" => PARENT_NAME.fetch(inheritance) }
        end
        out[allele_id] = others if others.any?
      end
    end
  end

  # allele_id => sample_id => [zygosity, depth, gq], for the affected relatives.
  def relative_calls(ids)
    return {} if @affected.empty? || ids.empty?

    VariantCall.where(analysis_run_id: @run.id, allele_id: ids, sample_id: @affected.map(&:id))
               .pluck(:allele_id, :sample_id, :zygosity, :depth, :genotype_quality)
               .each_with_object(Hash.new { |hash, key| hash[key] = {} }) do |(allele_id, sample_id, *call), out|
      out[allele_id][sample_id] = call
    end
  end

  def relatives_for(calls)
    @affected.each_with_object({ "affected_carriers" => [], "affected_noncarriers" => [], "affected_uncalled" => [] }) do |sample, out|
      zygosity, depth, gq = calls[sample.id]
      key = if CARRIES.include?(zygosity)
        "affected_carriers"
      elsif zygosity == VariantCall::HOM_REF && depth.to_i >= @min_depth && gq.to_i >= @min_gq
        "affected_noncarriers"
      else
        "affected_uncalled"
      end
      out[key] << sample.name
    end
  end

  def clinvar(payload)
    { "clinvar" => payload["clinvar_germline_classification"].presence || payload["clinvar_clnsig"],
      "stars" => payload["clinvar_review_stars"].to_i }
  end

  def field(key) = CandidateAnnotationJoin.field(ActiveRecord::Base.connection.quote(key))
end
