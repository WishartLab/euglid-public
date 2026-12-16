# Formatting for the case report (app/views/case_reports/report.html.erb), which
# is both the in-browser preview and the PDF's source.
module CaseReportsHelper
  CLASS_LABEL = {
    "pathogenic" => "Pathogenic", "likely_pathogenic" => "Likely pathogenic", "vus" => "Uncertain significance",
    "uncertain_significance" => "Uncertain significance", "likely_benign" => "Likely benign", "benign" => "Benign"
  }.freeze
  POINT_LABEL = { "met" => "Established", "partial" => "Partly", "against" => "Against", "unknown" => "Not assessed" }.freeze

  def report_class(value) = CLASS_LABEL[value.to_s] || value.to_s.tr("_", " ").presence || "—"

  def report_words(value) = value.to_s.tr("_", " ")

  # "PM2_Supporting" for a criterion found at other than its letter's strength.
  def report_criterion(code, strength)
    default = { "PVS" => "very_strong", "PS" => "strong", "PM" => "moderate", "PP" => "supporting",
                "BA" => "very_strong", "BS" => "strong", "BP" => "supporting" }[code.to_s[/\A[A-Z]+(?=\d)/]]
    strength.present? && strength.to_s != default ? "#{code}_#{strength.to_s.split('_').map(&:capitalize).join}" : code.to_s
  end

  def report_frequency(value)
    return "—" if value.nil? || value == ""

    number = value.to_f
    return "0" if number.zero?

    number >= 0.001 ? format("%.4f", number).sub(/0+\z/, "") : format("%.2e", number)
  end

  def report_date(value)
    return "—" if value.blank?

    Time.zone.parse(value.to_s).utc.strftime("%-d %B %Y")
  rescue ArgumentError
    value.to_s
  end

  def report_variant(finding)
    annotation = finding["annotation"] || {}
    hgvs = [ annotation["vep_hgvsc"]&.split(":")&.last, annotation["vep_hgvsp"]&.split(":")&.last ].compact.join(" ")
    coordinates = "#{finding['chrom']}:#{number_with_delimiter(finding['pos'])} #{finding['ref'].to_s.first(12)}>#{finding['alt'].to_s.first(12)}"
    hgvs.present? ? "#{hgvs} (#{coordinates})" : coordinates
  end

  def report_zygosity(finding, role = "proband")
    call = Array(finding["calls"]).find { |c| c["pedigree_role"] == role } || Array(finding["calls"]).first
    call ? report_words(call["zygosity"]).presence || call["genotype"] : "—"
  end

  def report_stars(value) = value.nil? ? "" : " (#{value.to_i} star#{'s' unless value.to_i == 1})"

  def report_sample_line(sample)
    [ sample["name"], report_words(sample["pedigree_role"]).presence, sample["sex"],
      { true => "affected", false => "unaffected" }[sample["affected"]] ].compact.join(", ")
  end
end
