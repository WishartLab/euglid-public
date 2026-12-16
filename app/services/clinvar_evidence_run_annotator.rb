# What is behind a ClinVar label, for the alleles the cascade surfaced.
#
# ClinvarRunAnnotator already writes the aggregate: a classification, a review
# status, a star count, a submitter count. That aggregate is what PP5 reads, and
# on its own it flattens the two things a reviewer most needs to separate — five
# accredited labs doing clinical testing against the same condition, and five
# literature-only entries with no assertion criteria. Both are "5 submitters at
# 1 star".
#
# This stage adds the breakdown: how the contributing submissions classified, under
# what review status, by what method, and how recently. It writes a summary rather
# than the rows, for the same reason GeneEvidenceRunAnnotator does — the relational
# rows stay queryable for a UI that wants submitter-level detail, and the payload
# stays a size a filter can scan.
class ClinvarEvidenceRunAnnotator < RunAnnotator
  # The two sources are loaded by one opt-in but are independent of each other, so
  # the fields are held apart. A host with only submissions loaded gets submission
  # fields published and citation fields left unpublished — which is the difference
  # between "no citations for this allele" and "citations were never looked up".
  SUBMISSION_FIELDS = %w[clinvar_submissions clinvar_submission_count clinvar_submission_conflict].freeze
  CITATION_FIELDS = %w[clinvar_citations clinvar_citation_count].freeze
  FIELDS = (SUBMISSION_FIELDS + CITATION_FIELDS).freeze

  FIELDS_BY_SOURCE = {
    "clinvar_submission" => SUBMISSION_FIELDS,
    "clinvar_citation" => CITATION_FIELDS
  }.freeze

  SOURCES = FIELDS_BY_SOURCE.keys.freeze

  # ClinVar's own three clinical groupings. A disagreement inside a grouping is
  # not a clinical disagreement: Benign versus Likely benign changes no decision,
  # and ClinVar does not report it as a conflict either. What matters is how many
  # groupings the contributing submissions span.
  GROUPS = {
    "pathogenic" => [ "pathogenic", "likely pathogenic", "pathogenic/likely pathogenic",
                     "pathogenic, low penetrance", "likely pathogenic, low penetrance" ],
    "uncertain" => [ "uncertain significance", "uncertain risk allele" ],
    "benign" => [ "benign", "likely benign", "benign/likely benign" ]
  }.freeze

  GROUP_BY_CLASSIFICATION = GROUPS.flat_map { |group, values| values.map { |v| [ v, group ] } }.to_h.freeze

  # One variation carries 8,010 citations (VariationID 17662). The count is the
  # honest figure; the list is a sample for display, and an unbounded one would put
  # a five-figure array into a jsonb column that filters scan.
  CITATION_LIMIT = 100

  def annotate!
    started = Time.current
    verify_loaded!
    retract_run_fields!(FIELDS)

    annotations = enrichment_scope(
      AlleleAnnotation
        .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
        .joins("JOIN run_variants ON run_variants.allele_id = allele_annotations.allele_id " \
               "AND run_variants.analysis_run_id = allele_annotations.analysis_run_id")
    )

    processed = 0
    matched = 0
    annotations.find_in_batches(batch_size: ALLELE_BATCH_SIZE) do |batch|
      variation_by_allele = batch.each_with_object({}) do |annotation, out|
        variation_id = annotation.payload["clinvar_variation_id"]
        out[annotation.allele_id] = variation_id.to_i if variation_id.present?
      end
      processed += variation_by_allele.size
      next if variation_by_allele.empty?

      variation_ids = variation_by_allele.values.uniq
      submissions = loaded?("clinvar_submission") ? submission_summaries(variation_ids) : {}
      citations = loaded?("clinvar_citation") ? citation_summaries(variation_ids) : {}

      patches = {}
      variation_by_allele.each do |allele_id, variation_id|
        summary = submissions[variation_id]
        citation = citations[variation_id]
        next if summary.nil? && citation.nil?

        merge_patch!(patches, allele_id, {
          "clinvar_submissions" => summary,
          "clinvar_submission_count" => summary&.fetch("total"),
          "clinvar_submission_conflict" => summary&.dig("conflict"),
          "clinvar_citations" => citation&.fetch("references"),
          "clinvar_citation_count" => citation&.fetch("total")
        })
      end
      writer.merge!(patches)
      matched += patches.size
    end

    fields = loaded_sources.flat_map { |source| FIELDS_BY_SOURCE.fetch(source) }
    publish_available_fields!(fields)
    receipt(
      processed: processed, matched: matched, fields: fields, started: started,
      "storage" => "postgresql:reference_evidence_records",
      "sources" => SOURCES.index_with { |source| ReferenceEvidenceRecord.where(source: source).count },
      "releases" => ReferenceDataRelease.stamp(%w[clinvar_citations clinvar_submissions])
    )
  end

  private

  def loaded_sources
    @loaded_sources ||= ReferenceEvidenceRecord.where(source: SOURCES).distinct.pluck(:source).sort
  end

  def loaded?(source) = loaded_sources.include?(source)

  # Either source alone is worth running for. Only their joint absence is a reason
  # to refuse, and then the message names the load that fixes it.
  def verify_loaded!
    return if loaded_sources.any?

    raise PreflightError,
          "ClinVar submission evidence not loaded: #{SOURCES.join(', ')}; run " \
          "`bundle exec rake annotations:load_knowledge SOURCES=clinvar`"
  end

  # Rolled up in SQL, not in Ruby. A well-studied variant has up to 109 submissions
  # but only a handful of distinct (classification, review status, method) triples,
  # so grouping server-side turns the whole batch into a few rows per variation
  # instead of every submission crossing the wire.
  def submission_summaries(variation_ids)
    counts = ReferenceEvidenceRecord
               .where(source: "clinvar_submission", variation_id: variation_ids)
               .group(:variation_id, :classification,
                      Arel.sql("payload->>'review_status'"),
                      Arel.sql("payload->>'method'"),
                      Arel.sql("payload->>'contributes'"))
               .count
    return {} if counts.empty?

    last_evaluated = ReferenceEvidenceRecord
                       .where(source: "clinvar_submission", variation_id: variation_ids)
                       .group(:variation_id)
                       .maximum(Arel.sql("payload->>'last_evaluated'"))

    grouped = counts.each_with_object(Hash.new { |hash, key| hash[key] = [] }) do |(key, count), out|
      variation_id, classification, review_status, method, contributes = key
      out[variation_id] << {
        classification: classification, review_status: review_status,
        method: method, contributes: contributes != "no", count: count
      }
    end

    grouped.to_h do |variation_id, rows|
      summary = summarise(rows)
      date = last_evaluated[variation_id]
      summary["last_evaluated"] = date if date.present?
      [ variation_id, summary ]
    end
  end

  def summarise(rows)
    contributing = rows.select { |row| row[:contributes] }
    {
      "total" => rows.sum { |row| row[:count] },
      "contributing" => contributing.sum { |row| row[:count] },
      "classifications" => tally(contributing, :classification),
      "review_status" => tally(contributing, :review_status),
      "methods" => tally(contributing, :method),
      "conflict" => conflict_level(contributing)
    }.compact
  end

  # Commonest first, ties broken by name so the same evidence always renders the
  # same way — a tally whose key order drifts between runs is a diff in every
  # receipt that quotes it.
  def tally(rows, field)
    rows.each_with_object(Hash.new(0)) do |row, out|
      value = row[field]
      out[value] += row[:count] if value.present?
    end.sort_by { |name, count| [ -count, name ] }.to_h.presence
  end

  # nil, not "none", when nothing classifiable contributed. A variation whose only
  # submissions are "drug response" has not been agreed upon — it has not been
  # assessed on this axis at all, and saying "none" would claim otherwise.
  def conflict_level(rows)
    groups = rows.filter_map { |row| GROUP_BY_CLASSIFICATION[row[:classification].to_s.downcase.strip] }.uniq
    return nil if groups.empty?
    return "none" if groups.one?

    groups.include?("pathogenic") && groups.include?("benign") ? "medically_significant" : "minor"
  end

  def citation_summaries(variation_ids)
    # Ordered because the list is a sample, not the whole set: one variation carries
    # 8,010 citations and only the first CITATION_LIMIT are stored. An unordered
    # pluck would put a different hundred in the payload on every re-run, which is
    # not something a recorded receipt can claim to reproduce. Insertion order is
    # the order NCBI lists them.
    rows = ReferenceEvidenceRecord
             .where(source: "clinvar_citation", variation_id: variation_ids)
             .order(:id)
             .pluck(:variation_id, Arel.sql("payload->>'source'"), Arel.sql("payload->>'id'"))
    return {} if rows.empty?

    rows.group_by(&:first).transform_values do |group|
      references = group.filter_map do |(_, source, id)|
        "#{source}:#{id}" if source.present? && id.present?
      end.uniq
      { "total" => references.size, "references" => references.first(CITATION_LIMIT) }
    end
  end
end
