require "json"

# ClinGen expert panels' gene-specific ACMG/AMP specifications, from the CSpec
# registry (cspec.genome.network; docs/VARIANT_PIPELINE.md, "Gene-specific
# rules"). A Variant Curation Expert Panel writes, for its genes, which criteria
# apply at which strengths and what its frequency cut-offs are: for MYH7 PVS1
# does not apply at all (loss of function is not the mechanism), BA1 is a
# filtering allele frequency of 0.1% and BS1 0.01%, against the 5% and 1% every
# gene gets by default.
#
# Two kinds of rule, read differently because they are published differently:
#
# - **Which strengths a criterion may take.** Structured data: each criterion
#   lists every strength as "Applicable" or "Not Applicable". Applied as given.
# - **BA1, BS1 and PM2's frequency cut-offs.** Prose only ("Allele frequency is
#   ≥0.001 based on the filtering allele frequency (FAF) in gnomAD..."). Read by
#   Frequency below, which accepts a cut-off only where the sentence states one
#   number in the criterion's direction; anything else stays EUGLID's default and
#   the panel's sentence is shown. Conditions the sentence adds (allele counts,
#   founder populations, coverage) are flagged, never checked.
#
# Plain Ruby on purpose: the compiled form is what the loader stores and what
# AcmgEvidence reads, and a rule that changes a classification should be testable
# against the registry's own documents without a database.
class ClingenSpecification
  SOURCE = "clingen_cspec".freeze
  REGISTRY = "https://cspec.genome.network/cspec".freeze
  RELEASED = "Released".freeze

  # CSpec's strength labels, strongest first. "Stand Alone" is BA1's.
  STRENGTHS = {
    "Stand Alone" => "stand_alone", "Very Strong" => "very_strong", "Strong" => "strong",
    "Moderate" => "moderate", "Supporting" => "supporting"
  }.freeze
  ORDER = %w[stand_alone very_strong strong moderate supporting].freeze
  FREQUENCY_CODES = %w[BA1 BS1 PM2].freeze
  TEXT_LIMIT = 700

  # One document from the registry (`/api/SequenceVariantInterpretation/id/GNxxx?detail=high`)
  # into one record per gene it covers.
  def self.compile(document)
    doc = document["data"] || document
    id = doc["@id"].to_s.split("/").last
    panel = doc.dig("affiliation", "label").to_s.strip
    doc.fetch("ruleSets", []).flat_map do |rule_set|
      criteria = compile_criteria(rule_set.fetch("criteriaCodes", []))
      rule_set.fetch("genes", []).map do |gene|
        diseases = Array(gene["diseases"])
        {
          "id" => id, "version" => doc["version"].to_s, "label" => doc["label"].to_s.strip,
          "panel" => panel, "url" => "#{REGISTRY}/ui/svi/doc/#{id}",
          "status" => status_of(doc), "gene" => gene["label"].to_s.strip,
          "diseases" => diseases.filter_map { |d| d["label"] }.uniq,
          "inheritance" => diseases.flat_map { |d| Array(d["modeOfInheritance"]).filter_map { |m| m["@label"] } }.uniq,
          "criteria" => criteria,
          "frequency" => FREQUENCY_CODES.to_h { |code| [ code, frequency_of(code, criteria[code]) ] }.compact
        }
      end
    end
  end

  def self.status_of(doc)
    status = doc["cspecStatus"] || doc["currentStatus"] || doc["status"]
    status.is_a?(Hash) ? (status["label"] || status["name"]).to_s : status.to_s
  end

  def self.compile_criteria(codes)
    codes.each_with_object({}) do |code, out|
      label = code["label"].to_s.strip
      next if label.empty?

      allowed = {}
      Array(code["evidenceStrengths"]).each do |entry|
        strength = STRENGTHS[entry["label"].to_s.strip] or next
        next unless applicable?(entry["applicability"])

        # The registry leaves a strength's description empty when the
        # criterion's own description covers it.
        description = entry["description"].to_s.strip
        allowed[strength] = clip(description.empty? ? code["description"] : description)
      end
      out[label] = { "strengths" => ORDER & allowed.keys, "text" => allowed }
    end
  end

  # The registry's words: "Applicable", "Applicable with VCEP specification",
  # "Applicable as originally described"; "Not applicable", "Not Applicable for
  # this VCEP". Read by the first word, or the two modified forms of "applies"
  # read as "does not" and a criterion the panel uses gets withdrawn.
  def self.applicable?(value) = value.to_s.strip.match?(/\Aapplicable\b/i)

  def self.frequency_of(code, criterion)
    return nil unless criterion

    readings = criterion["strengths"].filter_map do |strength|
      reading = Frequency.read(code, criterion["text"][strength].to_s)
      reading&.merge("strength" => strength)
    end
    readings.empty? ? nil : readings
  end

  def self.clip(text)
    value = text.to_s.strip
    value.length > TEXT_LIMIT ? "#{value[0, TEXT_LIMIT - 1]}…" : value
  end

  # Several released specifications for one gene (RYR1 for malignant
  # hyperthermia and for congenital myopathy, by disease). Which one applies
  # depends on the disease under review, which the variant does not say, so a
  # rule is kept only where every specification agrees on it; the rest are named
  # as differing.
  def self.merge(records)
    records = Array(records)
    return records.first&.merge("ids" => [ records.first["id"] ]) if records.size <= 1

    first, *rest = records
    criteria = {}
    differing = []
    (records.flat_map { |r| r["criteria"].keys }.uniq).each do |code|
      sets = records.map { |r| r.dig("criteria", code, "strengths") }
      if sets.uniq.size == 1 && sets.first
        criteria[code] = first["criteria"][code]
      else
        differing << code
      end
    end
    frequency = FREQUENCY_CODES.to_h do |code|
      values = records.map { |r| Array(r.dig("frequency", code)).map { |f| f.except("text") } }
      [ code, values.uniq.size == 1 ? first.dig("frequency", code) : nil ]
    end.compact
    differing |= FREQUENCY_CODES.select { |code| !frequency.key?(code) && records.any? { |r| r.dig("frequency", code) } }
    first.merge("ids" => records.map { |r| r["id"] }, "label" => records.map { |r| r["label"] }.join("; "),
                "criteria" => criteria, "frequency" => frequency, "differing" => differing.sort,
                "diseases" => records.flat_map { |r| r["diseases"] }.uniq)
  end

  # One gene's (merged) specification, as AcmgEvidence asks of it.
  class Rules
    # AcmgEvidence's strengths. BA1's "Stand Alone" is what it calls very strong.
    SYMBOL = { "stand_alone" => :very_strong, "very_strong" => :very_strong, "strong" => :strong,
               "moderate" => :moderate, "supporting" => :supporting }.freeze
    RANK = %i[very_strong strong moderate supporting].freeze
    RAISED_TO_PANEL = %w[PM2].freeze

    attr_reader :spec

    def initialize(spec)
      @spec = spec
    end

    def name = "#{spec['panel']} specification for #{spec['gene']} (#{Array(spec['ids']).join(', ')})"

    def summary
      { "ids" => Array(spec["ids"]), "panel" => spec["panel"], "label" => spec["label"],
        "version" => spec["version"], "gene" => spec["gene"], "url" => spec["url"],
        "differing" => (spec["differing"] unless Array(spec["differing"]).empty?) }.compact
    end

    # The panel's readable cut-offs for a frequency criterion, strongest first.
    def cut_offs(code)
      readings = Array(spec.dig("frequency", code)).reject { |reading| reading["unread"] }
      readings.sort_by { |reading| ORDER.index(reading["strength"]) || ORDER.size }
    end

    # Why a frequency criterion's cut-off stays EUGLID's default here, or nil.
    def unread(code)
      reading = Array(spec.dig("frequency", code)).find { |r| r["unread"] }
      reading && "the #{name} states it in a way EUGLID does not read (#{reading['unread']})"
    end

    def allowed(code)
      strengths = spec.dig("criteria", code, "strengths")
      strengths&.map { |strength| SYMBOL.fetch(strength) }&.uniq
    end

    # [:keep], [:withdraw, reason] or [:lower, strength, reason] for a criterion
    # EUGLID found at `strength`.
    def adjust(code, strength)
      allowed = allowed(code)
      return [ :keep ] if allowed.nil? || allowed.include?(strength)
      return [ :withdraw, "the #{name} does not use #{code}" ] if allowed.empty?

      levels = allowed.sort_by { |s| RANK.index(s) }.map { |s| s.to_s.tr("_", " ") }.join(", ")
      weaker = allowed.select { |s| RANK.index(s) > RANK.index(strength) }.min_by { |s| RANK.index(s) }
      return [ :lower, weaker, "the #{name} allows #{code} at #{levels} only" ] if weaker

      # PM2's condition is rarity, which EUGLID read; a panel that uses it only
      # at moderate (keeping the 2015 strength) means that rarity at moderate.
      if RAISED_TO_PANEL.include?(code)
        stronger = allowed.max_by { |s| RANK.index(s) }
        return [ :raise, stronger, "the #{name} uses #{code} at #{levels}" ]
      end

      [ :withdraw, "the #{name} uses #{code} only at #{levels}, under conditions EUGLID does not check" ]
    end
  end

  # A panel's frequency cut-off for one criterion at one strength, from its prose.
  module Frequency
    module_function

    # BA1 and BS1 fire at or above their cut-off; PM2 below it.
    DIRECTION = { "BA1" => :above, "BS1" => :above, "PM2" => :below }.freeze
    NUMBER = '(\d{1,3}(?:,\d{3})+|\d*\.\d+|\d+)'.freeze
    OPERATORS = {
      ">=" => /(?:≥|>=|=>|at least|no less than|greater than or equal to|equal to or greater than)/i,
      ">" => /(?:>|above|greater than|more than|higher than|exceeds?|exceeding)/i,
      "<=" => /(?:≤|<=|=<|at most|no more than|no greater than|less than or equal to|equal to or less than)/i,
      "<" => /(?:<|below|less than|lower than)/i
    }.freeze
    # gnomAD's filtering allele frequency is the lower bound of a 95% interval.
    FAF = /filtering|\bFAF\b|lower bound|faf95/i
    # Several panels state PM2 on the interval's upper bound, which gnomAD does
    # not publish (the MYH7 panel says so in its own text).
    UPPER_BOUND = /upper bound/i
    CONDITIONS = /\d[\d,]*\s*(?:alleles|chromosomes)|homozyg|hemizyg|coverage|founder|ashkenazi|finnish|amish|\bn\s*=\s*\d|minimum of|at least \d+ (?:alleles|individuals)|recessive|\bAR\b|\bmales\b|bottleneck/i

    # => { "threshold" => Float, "operator" => ">=" | ">" | "<=" | "<", "upper" => Float?,
    #      "basis" => "faf" | "af", "conditions" => true?, "text" => the sentence },
    #    { "unread" => reason, "text" => ... }, or nil when the text names no number.
    def read(code, text)
      plain = normalise(text)
      return nil if plain.empty?

      if plain.match?(UPPER_BOUND)
        return { "unread" => "the panel reads the upper bound of the allele frequency's 95% confidence " \
                             "interval, which gnomAD does not publish", "text" => sentence(plain) }
      end

      found = ranges(plain) + comparisons(plain)
      found.select! { |f| f[:value].positive? && f[:value] <= 0.5 }
      return nil if found.empty?

      direction = DIRECTION.fetch(code)
      wanted = found.select { |f| f[:direction] == direction }
      # Only BS1 is a band (below BA1); a "less than" in BA1's text is about something else.
      upper = code == "BS1" ? found.find { |f| f[:direction] == :below } : nil
      reading = choose(wanted, upper, direction)
      return { "unread" => reading, "text" => sentence(plain) } if reading.is_a?(String)

      reading.merge(
        "basis" => plain.match?(FAF) ? "faf" : "af",
        "conditions" => (true if plain.match?(CONDITIONS)),
        "text" => sentence(plain)
      ).compact
    end

    def choose(wanted, upper, direction)
      range = wanted.find { |f| f[:upper] } if upper || wanted.any? { |f| f[:upper] }
      return { "threshold" => range[:value], "operator" => ">=", "upper" => range[:upper] } if range

      values = same_cut_off(wanted.map { |f| f[:value] })
      return "the text states no cut-off in the criterion's direction" if values.empty?
      return "the text states more than one cut-off (#{values.map { |v| format('%g', v) }.join(', ')})" if values.size > 1

      # One cut-off written two ways ("1:30,000 (0.0033%)") is read as its
      # stricter rounding: the higher for a benign criterion, the lower for PM2.
      chosen = wanted.select { |f| (f[:value] - values.first).abs <= values.first * TOLERANCE }
                     .send(direction == :above ? :max_by : :min_by) { |f| f[:value] }
      reading = { "threshold" => chosen[:value], "operator" => chosen[:operator] }
      # "≥ 0.0003 but < 0.001": BS1's band below BA1, stated as two comparisons.
      reading["upper"] = upper[:value] if upper && direction == :above && upper[:value] > chosen[:value]
      reading
    end

    def comparisons(plain)
      OPERATORS.flat_map do |operator, pattern|
        plain.to_enum(:scan, /#{pattern}\s*(?:1\s*[:\/]\s*#{NUMBER}|1\s+in\s+#{NUMBER}|#{NUMBER}\s*(%)?)/i).map do
          match = Regexp.last_match
          ratio = match[1] || match[2]
          value = ratio ? 1.0 / number(ratio) : number(match[3]) / (match[4] ? 100.0 : 1.0)
          { value: value, operator: operator, direction: operator.start_with?(">") ? :above : :below }
        end
      end
    end

    # Values within this share of each other are one cut-off, rounded differently.
    TOLERANCE = 0.05

    def same_cut_off(values)
      values.sort.each_with_object([]) do |value, kept|
        kept << value unless kept.any? { |seen| (value - seen).abs <= seen * TOLERANCE }
      end
    end

    # "from 0.000043 (0.0043%) up to 0.00056 (0.056%)", "between 0.1% and 1%",
    # ">0.08% to 0.2%".
    def ranges(plain)
      pattern = /(?:from|between|>|≥|>=)\s*#{NUMBER}\s*(%)?\s*(?:\([^)]*\))?\s*(?:up to|to|and|-|–)\s*(?:<|≤|<=)?\s*#{NUMBER}\s*(%)?/i
      plain.to_enum(:scan, pattern).map do
        match = Regexp.last_match
        low = number(match[1]) / (match[2] ? 100.0 : 1.0)
        high = number(match[3]) / (match[4] ? 100.0 : 1.0)
        { value: low, upper: high, operator: ">=", direction: :above }
      end.select { |range| range[:upper] > range[:value] }
    end

    def number(text) = text.to_s.delete(",").to_f

    def normalise(text)
      text.to_s.gsub(/\\([<>_*\[\]()])/, '\1').gsub(/\*\*|__|`/, "").gsub(/(?<=\s|^)_|_(?=\s|$|[.,;:])/, "")
          .gsub("&lt;", "<").gsub("&gt;", ">").gsub(/\s+/, " ").strip
    end

    def sentence(plain) = plain.length > 300 ? "#{plain[0, 299]}…" : plain
  end
end
