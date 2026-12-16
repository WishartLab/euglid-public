# The published eTable shapes, generated from a run, with the receipt attached.
#
# The roadmap called eTables 2, 3 and 4 "literally the output shape", and it is
# right: they are what a rare-disease study publishes, and producing them directly
# is what makes a run's result checkable rather than asserted.
#
# **Two classification columns, never one.** eTable 2's "ACMG Classification" is a
# curator's call. This pipeline holds two different things — what AcmgEvidence
# suggested, and what a reviewer recorded in `variant_assessments` — and merging
# them would publish a suggestion as a finding, which is the single failure this
# whole artifact exists to prevent. So the export carries both, labelled, and the
# receipt says how many rows of how many carry a human's call.
#
# **A row nobody has assessed is exported.** Refusing until every candidate is
# classified would make the export useless mid-review, which is when a lab wants
# it. The assessment column reads "not assessed" — never blank, which a reader
# would take for benign, and never the suggestion.
class EtableExport
  # eTable 2, from the paper: ACMG/AMP classification of SNVs.
  SNV_COLUMNS = [
    "Patient ID", "Gene", "Variant", "Transcript", "HGVS", "Inheritance",
    "SIFT", "PolyPhen-2", "gnomAD", "MutationTaster",
    "ACMG Classification", "ACMG criteria",
    "Suggested classification", "Suggested criteria", "Reviewer", "Asserted at"
  ].freeze

  # eTable 3: ACMG/AMP classification of CNVs. The population columns are the
  # catalogs EUGLID loads, not the paper's three — DGV and DECIPHER are in the
  # structural set, gnomAD-SV is the rollup — so the header names what was
  # actually consulted rather than reproducing a column this pipeline cannot fill.
  CNV_COLUMNS = [
    "Patient ID", "Gene", "Variant", "Position", "Inheritance",
    "Population frequency", "Frequency source", "Benign gold standard",
    "ClinVar affected CNVs, same size or smaller",
    "ACMG Classification", "ClinGen sections",
    "Suggested classification", "Suggested score", "Reviewer", "Asserted at"
  ].freeze

  # eTable 4: the in-silico panel, one row per variant per tool. Long rather than
  # wide because which tools answered varies per variant, and a wide table would
  # need a column for every predictor this pipeline can read whether or not any
  # row used it.
  INSILICO_COLUMNS = [ "Patient ID", "Gene", "Variant", "Tool", "Prediction", "Score" ].freeze

  # source payload key -> the name the paper prints
  PREDICTORS = {
    "sift_pred" => [ "SIFT", "sift_score" ],
    "polyphen2_hdiv_pred" => [ "PolyPhen-2 HDIV", "polyphen2_hdiv_score" ],
    "mutationtaster_pred" => [ "MutationTaster", "mutationtaster_score" ],
    "provean_pred" => [ "PROVEAN", "provean_score" ],
    "metasvm_pred" => [ "MetaSVM", "metasvm_score" ],
    "metarnn_pred" => [ "MetaRNN", "metarnn_score" ],
    "mcap_pred" => [ "M-CAP", "mcap_score" ],
    "alphamissense_pred" => [ "AlphaMissense", "alphamissense_score" ],
    "revel_score" => [ "REVEL", "revel_score" ],
    "cadd_phred" => [ "CADD", "cadd_phred" ],
    "phylop100way" => [ "phyloP 100-way", "phylop100way" ],
    "gerp_rs" => [ "GERP++ RS", "gerp_rs" ]
  }.freeze

  TABLES = { "etable2" => :snv, "etable3" => :cnv, "etable4" => :insilico }.freeze

  # What a reader must see in place of a classification nobody made. Not blank —
  # an empty cell in a classification column reads as benign to anyone skimming.
  UNASSESSED = "not assessed".freeze

  Table = Data.define(:name, :columns, :rows, :receipt)

  def initialize(run, scope: :candidates)
    @run = run
    @scope = scope
  end

  def table(name)
    kind = TABLES.fetch(name.to_s) do
      raise ArgumentError, "unknown table #{name.inspect} — known: #{TABLES.keys.join(', ')}"
    end
    rows = send("#{kind}_rows")
    Table.new(name: name.to_s, columns: columns_for(kind), rows: rows, receipt: receipt(rows))
  end

  private

  attr_reader :run, :scope

  def columns_for(kind)
    { snv: SNV_COLUMNS, cnv: CNV_COLUMNS, insilico: INSILICO_COLUMNS }.fetch(kind)
  end

  # The reproducibility half. A table of variants with no statement of what
  # produced it is a claim nobody can check, which is the opposite of the point.
  def receipt(rows)
    assessed = rows.count { |r| r["ACMG Classification"] && r["ACMG Classification"] != UNASSESSED }
    run_receipt(rows: rows.size, assessed: assessed)
  end

  public

  # The receipt with the row counts supplied, for an export that is not one of
  # the eTables — the annotated VCF carries the same one in its header.
  def run_receipt(rows:, assessed:)
    {
      "analysis_run" => run.id,
      "research_use_notice" => VariantResearchUse::HUMAN,
      "terms" => VariantResearchUse::TERMS,
      "job" => run.job.job_id,
      "generated_at" => Time.current.utc.iso8601,
      "assembly" => run.assembly_accession,
      "annotation_provider" => run.annotation_provider,
      "study_design" => run.study_design,
      "pipeline_version" => run.pipeline_version,
      "normalization_status" => run.normalization_status,
      "records" => { "in" => run.records_in, "loaded" => run.records_loaded,
                     "rejected" => run.records_rejected },
      "scope" => scope.to_s,
      "rows" => rows,
      # Stated on the receipt, not only implied by the column: a table where two
      # of forty rows carry a human's call is a very different document from one
      # where forty do, and a reader skimming the classification column cannot
      # tell the difference at a glance.
      "rows_with_a_reviewer_assessment" => assessed,
      "phenotype_terms" => run.phenotype_terms,
      # Which version of every catalog produced these rows. The filter sets and
      # their definition hashes say what the code was; without this the receipt
      # says nothing about the data, which is the half that changes. "PM2
      # declined" means one thing against gnomAD v4.1 and another against v4.2,
      # and the table read identically either way.
      "catalogs" => CatalogSnapshot.for(run),
      "passes" => run.analysis_passes.includes(:filter_set).map do |pass|
        {
          "template" => pass.template, "ordinal" => pass.ordinal, "label" => pass.label,
          "evaluated" => !pass.variant_count.nil?,
          "variant_count" => pass.variant_count,
          "unavailable_fields" => pass.unavailable_fields,
          "filter_set" => { "name" => pass.filter_set.name,
                            "version" => pass.filter_set.version,
                            "definition_hash" => pass.filter_set.definition_hash }
        }
      end,
      "tool_versions" => receipt_tool_versions
    }
  end

  # How many header contigs a receipt names outright before it counts the rest.
  OUTSIDE_REFERENCE_NAMED = 10

  private

  # The run's stage receipts, with one list cut short. A whole-genome VCF header
  # declares thousands of HLA, decoy and alt contigs the reference has no
  # sequence for (3,341 on the CEPH trio), and naming every one put more than
  # 3,000 lines of contig names above the first row of each table. The count
  # stays exact; the run record keeps the full list.
  def receipt_tool_versions
    versions = run.tool_versions || {}
    outside = versions.dig("_normalize", "outside_reference")
    contigs = outside.is_a?(Hash) ? outside["contigs"] : nil
    return versions unless contigs.is_a?(Array) && contigs.size > OUTSIDE_REFERENCE_NAMED

    short = outside.except("contigs").merge(
      "contig_count" => contigs.size,
      "contigs_first" => contigs.first(OUTSIDE_REFERENCE_NAMED)
    )
    versions.merge("_normalize" => versions["_normalize"].merge("outside_reference" => short))
  end

  def rows_scope
    base = run.run_variants.includes(:allele)
    scope.to_s == "all" ? base : base.surfaced
  end

  def payloads(allele_ids)
    RunPayloads.fetch(run, allele_ids, source_key: source_key)
  end

  def source_key
    run.annotation_provider == AnalysisRun::PROVIDER_NATIVE ? AlleleAnnotation::NATIVE_SOURCE
                                                            : run.annotation_profile&.key
  end

  def assessments(allele_ids)
    VariantAssessment.current.where(analysis_run_id: run.id, allele_id: allele_ids)
                     .order(:asserted_at).index_by(&:allele_id)
  end

  def reviewers(rows)
    ids = rows.map(&:author_user_id).uniq
    User.where(id: ids).pluck(:id, :email).to_h
  end

  def proband
    @proband ||= run.samples.find_by(pedigree_role: Sample::PROBAND) || run.samples.order(:ordinal).first
  end

  # The paper's "Patient ID" is the family identifier a lab assigns. The proband's
  # sample name is the nearest thing this pipeline holds, and using it is better
  # than inventing an id nobody can trace back to a person.
  def patient_id = proband&.name || "run #{run.id}"

  def each_row
    return enum_for(:each_row) unless block_given?

    rows = rows_scope.to_a
    ids = rows.map(&:allele_id)
    payload_by_allele = payloads(ids)
    assessed = assessments(ids)
    emails = reviewers(assessed.values)

    rows.each do |rv|
      yield rv, (payload_by_allele[rv.allele_id] || {}), assessed[rv.allele_id], emails
    end
  end

  def snv_rows
    each_row.reject { |_rv, payload, _a, _e| payload["cnv_kind"].present? }
            .map do |rv, payload, assessment, emails|
      {
        "Patient ID" => patient_id,
        "Gene" => gene_of(payload),
        "Variant" => variant_label(rv),
        # VEP's MANE Select where there is one, which is what makes the choice of
        # transcript defensible rather than arbitrary (E12). ANNOVAR names a
        # transcript per consequence and has no opinion about which is canonical,
        # so before VEP this column was blank on every row.
        "Transcript" => payload["vep_mane_select"] || payload["vep_transcript"] ||
                        payload["transcript"] || payload["refgene_transcript"],
        # The form a paper and a clinical report both use, and the reason E12 was
        # worth its infrastructure: "NM_006245.4:c.592G>A (p.Glu198Lys)".
        "HGVS" => [ payload["vep_hgvsc"], payload["vep_hgvsp"] ].compact.join(" "),
        "Inheritance" => rv.inheritance,
        "SIFT" => payload["sift_pred"],
        "PolyPhen-2" => payload["polyphen2_hdiv_pred"],
        "gnomAD" => payload["gnomad_exome_all"] || payload["gnomad_genome_all"],
        "MutationTaster" => payload["mutationtaster_pred"]
      }.merge(classification_columns(payload, assessment, emails, criteria_key: "acmg_criteria"))
    end
  end

  def cnv_rows
    each_row.select { |_rv, payload, _a, _e| payload["cnv_kind"].present? }
            .map do |rv, payload, assessment, emails|
      {
        "Patient ID" => patient_id,
        "Gene" => gene_of(payload),
        # A copy-number record's POS is the padding base before the event (VCF 4.x,
        # symbolic or sequence-resolved alike), so the span starts one base later
        # and its length is END - POS, as the paper's eTable 3 writes it.
        "Variant" => "#{payload['cnv_kind']} #{[ rv.allele.end_pos - rv.allele.pos, 1 ].max} bp",
        "Position" => "#{rv.allele.chrom_label}:#{rv.allele.pos + 1}-#{rv.allele.end_pos}",
        "Inheritance" => rv.inheritance,
        "Population frequency" => payload["cnv_population_frequency"],
        "Frequency source" => payload["cnv_population_frequency_source"],
        "Benign gold standard" => payload["cnv_benign_gold_standard"],
        # ClinGen section 4's candidates that can count: pathogenic ClinVar CNVs in
        # affected individuals over the same genes, the same size or smaller.
        # Blank on an annotation from before the structural source looked.
        "ClinVar affected CNVs, same size or smaller" => payload["cnv_clinvar_case_within_count"],
        # The sections behind the suggested score, with their points, as the paper
        # lists "1A, 2G, 3A, 4C, 5A". It was in the header and never filled.
        "ClinGen sections" => clingen_sections(payload)
      }.merge(classification_columns(payload, assessment, emails,
                                     criteria_key: "cnv_score_sections",
                                     suggested_key: "cnv_classification",
                                     suggested_extra: [ "Suggested score", payload["cnv_score"] ]))
    end
  end

  def clingen_sections(payload)
    sections = payload["cnv_score_sections"]
    return nil unless sections.is_a?(Hash) && sections.any?

    sections.map { |code, section| "#{code} (#{format('%+.2f', section.to_h['points'].to_f)})" }.join(", ")
  end

  def insilico_rows
    each_row.flat_map do |rv, payload, _assessment, _emails|
      PREDICTORS.filter_map do |key, (label, score_key)|
        call = payload[key]
        score = payload[score_key]
        next if call.nil? && score.nil?

        {
          "Patient ID" => patient_id, "Gene" => gene_of(payload),
          "Variant" => variant_label(rv), "Tool" => label,
          # A threshold-only predictor (REVEL, CADD) has a score and no call; a
          # categorical one has both. Neither is rendered as the other.
          "Prediction" => (call == score ? nil : call), "Score" => score
        }
      end
    end
  end

  def classification_columns(payload, assessment, emails, criteria_key:,
                             suggested_key: "acmg_classification", suggested_extra: nil)
    columns = {
      "ACMG Classification" => assessment&.classification || UNASSESSED,
      "ACMG criteria" => assessment ? assessment.criteria.join(", ") : nil,
      "Suggested classification" => payload[suggested_key],
      "Suggested criteria" => Array(payload[criteria_key]).map { |c|
        c.is_a?(Hash) ? c["code"] : c
      }.join(", ").presence,
      "Reviewer" => assessment && emails[assessment.author_user_id],
      "Asserted at" => assessment&.asserted_at&.iso8601
    }
    return columns unless suggested_extra

    columns.merge(suggested_extra[0] => suggested_extra[1]).except("Suggested criteria")
  end

  def gene_of(payload)
    payload["gene_symbol"] || payload["cnv_gene_symbols"] || payload["sv_gene_symbols"] || payload["dbnsfp_gene_symbol"] ||
      payload["pext_gene_symbol"] || payload["clinvar_gene_symbol"]
  end

  def variant_label(rv)
    allele = rv.allele
    "#{allele.chrom_label}:#{allele.pos} #{allele.ref}>#{allele.alt}"
  end
end
