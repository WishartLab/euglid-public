class Api::Internal::ClinvarController < Api::Internal::BaseController
  # POST /api/internal/clinvar/matches_for_chrom
  # Body: { chrom:, positions: [int, ...] }
  # Returns: { exact_pos: [...], matched_exact_keys: [[chrom,pos,ref,alt], ...] }
  def matches_for_chrom
    chrom     = params[:chrom].to_s
    positions = Array(params[:positions]).map(&:to_i)
    return render(json: { exact_pos: [], matched_exact_keys: [] }) if chrom.blank? || positions.empty?

    rows = ClinvarVariant.where(chrom: chrom, pos: positions)
                         .pluck(:pos, :ref, :alt)

    render json: {
      exact_pos:          rows.map(&:first).uniq,
      matched_exact_keys: rows.map { |pos, ref, alt| [chrom, pos, ref, alt] }
    }
  end

  # POST /api/internal/clinvar/batch_exact_lookup
  # Body: { keys: [[chrom,pos,ref,alt], ...] }
  # Returns: { annotations: [{key: [...], annotation: {...}}, ...] }
  def batch_exact_lookup
    keys = Array(params[:keys])
    return render(json: { annotations: [] }) if keys.empty?

    annotations = []
    keys.each_slice(2_000) do |batch|
      chroms = batch.map(&:first).uniq
      variants = ClinvarVariant.where(chrom: chroms).index_by { |v| [v.chrom, v.pos, v.ref, v.alt] }

      batch.each do |key|
        key_arr = Array(key).map { |x| x.is_a?(Integer) ? x : x.to_s }
        chrom, pos, ref, alt = key_arr[0], key_arr[1].to_i, key_arr[2], key_arr[3]
        v = variants[[chrom, pos, ref, alt]]
        next unless v

        annotations << {
          key: [chrom, pos, ref, alt],
          annotation: serialize_variant(v)
        }
      end
    end

    render json: { annotations: annotations }
  end

  # POST /api/internal/clinvar/annotate_variants
  # Body: { variants: [{chrom, pos, ref, alt, ...other fields ignored}] }
  # Returns: { variants: [ ...each with an added "clinvar" field when matched... ] }
  def annotate_variants
    variants = Array(params[:variants])
    return render(json: { variants: [] }) if variants.empty?

    by_chrom = variants.group_by { |v| v["chrom"] || v[:chrom] }

    clinvar_index = {}
    by_chrom.each do |chrom, vs|
      positions = vs.map { |v| (v["pos"] || v[:pos]).to_i }.uniq
      ClinvarVariant.where(chrom: chrom, pos: positions).find_each do |cv|
        clinvar_index[[cv.chrom, cv.pos, cv.ref, cv.alt]] = serialize_variant(cv)
      end
    end

    annotated = variants.map do |v|
      key = [v["chrom"] || v[:chrom], (v["pos"] || v[:pos]).to_i, v["ref"] || v[:ref], v["alt"] || v[:alt]]
      match = clinvar_index[key]
      match ? v.merge("clinvar" => match) : v
    end

    render json: { variants: annotated }
  end

  private

  def serialize_variant(cv)
    {
      variation_id:             cv.variation_id,
      allele_id:                cv.allele_id,
      rs_id:                    cv.rs_id,
      clinical_significance:    cv.clinical_significance,
      conflicting_significance: cv.conflicting_significance,
      review_status:            cv.review_status,
      review_stars:             cv.review_stars,
      disease_names:            cv.disease_names,
      gene_info:                cv.gene_info,
      molecular_consequence:    cv.molecular_consequence,
      variant_type:             cv.variant_type,
      variant_type_so:          cv.variant_type_so,
      origin:                   cv.origin,
      hgvs:                     cv.hgvs,
      other_identifiers:        cv.other_identifiers,
      af_esp:                   cv.af_esp,
      af_exac:                  cv.af_exac,
      af_tgp:                   cv.af_tgp,
      # --- Tier 1 enrichment (variant_summary.txt) ---
      gene_symbol:                 cv.gene_symbol,
      gene_id:                     cv.gene_id,
      hgnc_id:                     cv.hgnc_id,
      germline_classification:     cv.germline_classification,
      clin_sig_simple:             cv.clin_sig_simple,
      somatic_clinical_impact:     cv.somatic_clinical_impact,
      oncogenicity_classification: cv.oncogenicity_classification,
      last_evaluated:              cv.last_evaluated,
      number_submitters:           cv.number_submitters,
      rcv_accessions:              cv.rcv_accessions,
      clingen_allele_id:           cv.clingen_allele_id,
      omim_ids:                    cv.omim_ids,
      scv_ids:                     cv.scv_ids,
      conditions:                  cv.conditions,
      clinvar_url:              "https://www.ncbi.nlm.nih.gov/clinvar/variation/#{cv.variation_id}/"
    }
  end
end
