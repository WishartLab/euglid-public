# How the ACMG suggester compares with expert panels (X2).
#
# Scores an analysis run of ClingenTruthSet's VCF against the curations it was
# built from, joined by the ClinGen allele id each run variant carries in
# `extra["CAID"]`. Two readings, because they answer different questions:
#
# **Class.** The panel's five-tier class against the suggestion, as a matrix and
# at the boundaries published classifiers disagree on most (P against LP, LP
# against VUS, LB against VUS). The suggestion is recombined without PP5 and BP6
# first: both read ClinVar, which carries these same expert curations, so leaving
# them in would score ClinVar against itself.
#
# **Criterion.** For every criterion a single-sample run can compute, how often
# the suggester applied it where the panel did (recall) and how often the panel
# applied it where the suggester did (precision), and whether the strengths agree.
# Criteria the suggester cannot compute (PS3, PS4, PP4, PM3, PP1 and the trio
# ones, for one sample) are counted as the panel applied them, which is why a
# suggested class is expected to fall short of the panel's.
class AcmgConcordance
  CLASSES = %w[pathogenic likely_pathogenic uncertain_significance likely_benign benign].freeze
  SIDE = { "pathogenic" => "pathogenic", "likely_pathogenic" => "pathogenic", "uncertain_significance" => "uncertain",
           "likely_benign" => "benign", "benign" => "benign" }.freeze

  # Computable from one sample's payload. PS2 and PM6 need parents, PP4 a
  # phenotype; PP5 and BP6 are scored but kept out of the class (above).
  COMPUTED = %w[PVS1 PS1 PM1 PM2 PM4 PM5 PP2 PP3 BA1 BS1 BS2 BP3 BP4 BP7].freeze
  CIRCULAR = %w[PP5 BP6].freeze

  def initialize(run, curations_path)
    @run = run
    @curations = Hash.new { |h, k| h[k] = [] }
    File.foreach(curations_path) do |line|
      curation = JSON.parse(line)
      @curations[curation["caid"]] << curation
    end
  end

  def score
    rows = scored_rows
    {
      "analysis_run" => @run.id,
      "curations" => @curations.values.sum(&:size),
      "curated_alleles" => @curations.size,
      "alleles_in_run" => rows.map { |r| r[:caid] }.uniq.size,
      "class" => class_summary(rows),
      "class_with_clinvar_criteria" => class_summary(rows, key: :suggested_with_clinvar),
      "criteria" => criteria_summary(rows),
      "circular_criteria" => criteria_summary(rows, codes: CIRCULAR),
      "not_computed" => not_computed(rows)
    }
  end

  def rows = scored_rows

  private

  def scored_rows
    @scored_rows ||= begin
      out = []
      @run.run_variants.select(:id, :allele_id, :extra).find_in_batches(batch_size: 5_000) do |batch|
        by_caid = batch.filter_map { |rv| [ rv.allele_id, rv.extra.to_h["CAID"] ] if rv.extra.to_h["CAID"] }.to_h
        payloads = RunPayloads.fetch(@run, by_caid.keys)
        by_caid.each do |allele_id, caid|
          suggested = suggestion(payloads[allele_id] || {})
          @curations[caid].each do |curation|
            out << { caid: caid, truth: curation["assertion"], met: curation["met"].to_h, not_met: curation["not_met"].map(&:first),
                     panel: curation["panel"], **suggested }
          end
        end
      end
      out
    end
  end

  # The suggestion as criteria with strengths, and its class with and without the
  # two ClinVar-reading criteria.
  def suggestion(payload)
    evidence = payload["acmg_evidence"].to_h
    criteria = Array(payload["acmg_criteria"]).to_h { |code| [ code, evidence.dig(code, "strength").to_s ] }
    without = criteria.except(*CIRCULAR)
    {
      criteria: criteria,
      suggested: classify(without),
      suggested_with_clinvar: payload["acmg_classification"].presence || classify(criteria)
    }
  end

  def classify(criteria)
    pathogenic = criteria.select { |code, _| code.start_with?("P") }.values.map(&:to_sym)
    benign = criteria.select { |code, _| code.start_with?("B") }.values.map(&:to_sym)
    AcmgCombiner.classify(pathogenic: pathogenic, benign: benign).to_s
  end

  def class_summary(rows, key: :suggested)
    matrix = CLASSES.to_h { |truth| [ truth, CLASSES.to_h { |s| [ s, 0 ] } ] }
    rows.each { |r| matrix[r[:truth]][r[key]] += 1 if matrix.dig(r[:truth], r[key]) }
    total = rows.size
    exact = rows.count { |r| r[:truth] == r[key] }
    side = rows.count { |r| SIDE[r[:truth]] == SIDE[r[key]] }
    {
      "n" => total, "matrix" => matrix,
      "exact" => fraction(exact, total), "same_side" => fraction(side, total),
      # Where published classifiers part company (the reason X2 names them).
      "boundaries" => {
        "pathogenic_called_pathogenic_or_likely" => side_rate(rows, key, "pathogenic", %w[pathogenic likely_pathogenic]),
        "likely_pathogenic_called_likely_pathogenic" => side_rate(rows, key, "likely_pathogenic", %w[likely_pathogenic]),
        "likely_pathogenic_called_uncertain" => side_rate(rows, key, "likely_pathogenic", %w[uncertain_significance]),
        "likely_benign_called_benign_side" => side_rate(rows, key, "likely_benign", %w[likely_benign benign]),
        "likely_benign_called_uncertain" => side_rate(rows, key, "likely_benign", %w[uncertain_significance]),
        "benign_side_called_pathogenic_side" => fraction(
          rows.count { |r| SIDE[r[:truth]] == "benign" && SIDE[r[key]] == "pathogenic" },
          rows.count { |r| SIDE[r[:truth]] == "benign" })
      }
    }
  end

  def side_rate(rows, key, truth, called)
    subset = rows.select { |r| r[:truth] == truth }
    fraction(subset.count { |r| called.include?(r[key]) }, subset.size)
  end

  def criteria_summary(rows, codes: COMPUTED)
    codes.to_h do |code|
      suggested = rows.select { |r| r[:criteria].key?(code) }
      met = rows.select { |r| r[:met].key?(code) }
      both = rows.select { |r| r[:criteria].key?(code) && r[:met].key?(code) }
      [ code, {
        "suggested" => suggested.size, "panel_met" => met.size, "both" => both.size,
        "precision" => fraction(both.size, suggested.size),
        "recall" => fraction(both.size, met.size),
        # Suggested where the panel recorded the criterion as considered and not met,
        # the sharper kind of disagreement than a criterion the panel left unmentioned.
        "suggested_where_panel_not_met" => suggested.count { |r| r[:not_met].include?(code) },
        "same_strength" => fraction(both.count { |r| r[:criteria][code] == r[:met][code] }, both.size),
        "firing_rate" => fraction(suggested.size, rows.size)
      } ]
    end
  end

  def not_computed(rows)
    computed = COMPUTED + CIRCULAR
    rows.flat_map { |r| r[:met].keys - computed }.tally.sort_by { |code, n| [ -n, code ] }.to_h
  end

  def fraction(numerator, denominator)
    denominator.zero? ? nil : (numerator.to_f / denominator).round(4)
  end
end
