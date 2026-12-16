# Evidence codes in, a classification out, on ClinGen's points scale: the
# Bayesian adaptation of Richards et al. 2015 (Tavtigian et al., Hum Mutat
# 2018; the point bands of Tavtigian et al., Hum Mutat 2020) that ClinGen's SVI
# adopted. Each code counts by its *assigned* strength — very strong 8, strong
# 4, moderate 2, supporting 1, benign codes negative — and the sum falls in a
# band: pathogenic >= 10, likely pathogenic 6 to 9, uncertain 0 to 5, likely
# benign -1 to -6, benign <= -7.
#
# Until 2 December 2026 this applied Richards' Table 5 combining rules. Those
# rules have no row for a moderate or strong benign code other than BS, so the
# calibrated BP4 strengths ClinGen recommends (Pejaver et al. 2022) were lost,
# and they read PVS1 with PM2_Supporting as uncertain where ClinGen calls it
# likely pathogenic. On the 13,122 expert-panel curations in the ClinGen
# Evidence Repository (27 October export), the points scale reproduces the
# panels' own classes from the panels' own codes for 95.3% of variants, Table 5
# for 92.3%.
#
# Two callers, and the fact that it is the same arithmetic for both is the whole
# reason this class exists:
#
#   AcmgEvidence            combines the criteria it *suggested*, to show where an
#                           automated reading of the annotations lands.
#   VariantAssessment       combines the criteria a human *confirmed*, which is the
#                           only combination this project treats as meaningful.
#
# The scale written twice is how the class beside "Suggested ACMG evidence" and the
# class on the recorded assessment end up disagreeing about one variant, with
# nothing on screen to say which one is wrong. So AcmgEvidence delegates here
# rather than keeping its own copy, and the reviewer's panel asks this over HTTP
# rather than reimplementing it in JavaScript.
#
# What this does NOT do is decide anything. The scale is arithmetic over evidence
# somebody else assigned; every judgement lives in which codes go in. A reviewer
# may record a classification that differs from what this returns — ACMG expects
# that, and the endpoint requires them to say why (see
# Api::VariantAssessmentsController).
class AcmgCombiner
  # The 2015 vocabulary, complete. PP5 and BP6 are included although ClinGen's
  # SVI recommendation (2018) retired both: the published NeWGS methods this
  # pipeline reproduces used PP5, AcmgEvidence still asserts it, and a reviewer
  # replaying a published case has to be able to record the code the paper used.
  PATHOGENIC_CODES = %w[PVS1 PS1 PS2 PS3 PS4 PM1 PM2 PM3 PM4 PM5 PM6
                        PP1 PP2 PP3 PP4 PP5].freeze
  BENIGN_CODES = %w[BA1 BS1 BS2 BS3 BS4 BP1 BP2 BP3 BP4 BP5 BP6 BP7].freeze
  CODES = (PATHOGENIC_CODES + BENIGN_CODES).freeze

  # The strength a code's own prefix implies, before any modifier.
  #
  # BA is stand-alone: on its own it is benign (see `classify`). It is carried
  # as :very_strong because AcmgEvidence has assigned BA1 that strength since it
  # was written, and naming a sixth strength would give the two directions
  # different vocabularies. No other benign code reaches very strong here:
  # AcmgEvidence holds a calibrated BP4 at strong.
  PREFIX_STRENGTH = {
    "PVS" => :very_strong, "PS" => :strong, "PM" => :moderate, "PP" => :supporting,
    "BA" => :very_strong, "BS" => :strong, "BP" => :supporting
  }.freeze

  # ClinGen SVI strength-modifier notation — PVS1_Moderate, PM2_Supporting. This
  # is how a curator writes "the code applies, at a strength other than its
  # letter", and it is not decoration: PM2 at moderate reaches likely-pathogenic
  # with two supporting codes, and PM2_Supporting does not.
  MODIFIERS = {
    "verystrong" => :very_strong, "standalone" => :very_strong,
    "strong" => :strong, "moderate" => :moderate, "supporting" => :supporting
  }.freeze

  # Points per assigned strength, and the band edges (Tavtigian et al. 2020).
  POINTS = { very_strong: 8, strong: 4, moderate: 2, supporting: 1 }.freeze
  PATHOGENIC_POINTS = 10
  LIKELY_PATHOGENIC_POINTS = 6
  BENIGN_POINTS = -7

  # The output vocabulary. VariantAssessment stores "vus" for the middle
  # term; the translation is explicit there rather than by coincidence of naming.
  CLASSIFICATIONS = %i[pathogenic likely_pathogenic uncertain_significance
                       likely_benign benign].freeze

  Code = Data.define(:token, :code, :strength, :direction) do
    def pathogenic? = direction == :pathogenic
    def benign? = direction == :benign
    # True when a modifier moved the code off the strength its letter implies.
    def modified? = token != code
    def to_h = { "token" => token, "code" => code, "strength" => strength.to_s,
                 "direction" => direction.to_s }
  end

  Result = Data.define(:classification, :points, :pathogenic, :benign, :unrecognized) do
    def recognized = pathogenic + benign
    def to_h
      {
        "classification" => classification.to_s,
        "points" => points,
        "pathogenic" => pathogenic.map(&:to_h),
        "benign" => benign.map(&:to_h),
        "unrecognized" => unrecognized
      }
    end
  end

  # The suffix each strength is written with in modifier notation.
  STRENGTH_TOKENS = { very_strong: "VeryStrong", strong: "Strong",
                      moderate: "Moderate", supporting: "Supporting" }.freeze

  class << self
    # Every code, its direction, the strength its letter implies, and the exact
    # token to send for each strength.
    #
    # Handed to the reviewer's panel rather than hardcoded there. The panel needs
    # to offer "PM2 at supporting" as a choice and turn it back into a string this
    # class will parse, and a JavaScript copy of the code list plus the naming
    # rule is two more places for the vocabulary to drift — quietly, because an
    # unrecognized token is rejected at the boundary and looks like a typo rather
    # than a version skew.
    def vocabulary
      CODES.index_with do |code|
        default = PREFIX_STRENGTH[prefix(code)]
        {
          "direction" => (PATHOGENIC_CODES.include?(code) ? "pathogenic" : "benign"),
          "default" => default.to_s,
          "tokens" => STRENGTH_TOKENS.to_h do |strength, suffix|
            [ strength.to_s, strength == default ? code : "#{code}_#{suffix}" ]
          end
        }
      end
    end

    # The entry point for a set of codes as a human writes them.
    def from_codes(tokens)
      parsed = Array(tokens).map { |token| [ token, parse(token) ] }
      unrecognized = parsed.filter_map { |token, code| token.to_s if code.nil? }
      codes = parsed.filter_map(&:last)
      path, benign = codes.partition(&:pathogenic?)

      Result.new(
        classification: classify(pathogenic: path.map(&:strength), benign: benign.map(&:strength)),
        points: points(path.map(&:strength)) - points(benign.map(&:strength)),
        pathogenic: path, benign: benign, unrecognized: unrecognized
      )
    end

    # "PM2" or "PM2_Supporting" -> a Code, or nil when it is neither.
    def parse(token)
      text = token.to_s.strip
      return nil if text.empty?

      base, modifier = text.split("_", 2)
      base = base.upcase
      return nil unless CODES.include?(base)

      strength = modifier ? MODIFIERS[modifier.delete("_ ").downcase] : PREFIX_STRENGTH[prefix(base)]
      return nil if strength.nil?

      Code.new(token: text, code: base, strength: strength,
               direction: PATHOGENIC_CODES.include?(base) ? :pathogenic : :benign)
    end

    def recognized?(token) = !parse(token).nil?

    # Counted by *assigned* strength rather than by the code's letter, so a PVS1
    # a curator downgraded counts as moderate. Takes bare strength symbols
    # because AcmgEvidence arrives holding its own Criterion objects and there is
    # no reason for either caller to learn the other's type.
    #
    # BA1 is stand-alone, as ACMG and ClinGen both define it, and is not added
    # into the sum. Against pathogenic evidence that by itself reaches likely
    # pathogenic, the answer is uncertain rather than benign: evidence pointing
    # both ways is the case an analyst most needs to see, and a stand-alone code
    # hiding it would be the worst place to lose it.
    def classify(pathogenic:, benign:)
      for_pathogenic = points(pathogenic)
      if benign.include?(:very_strong)
        return for_pathogenic >= LIKELY_PATHOGENIC_POINTS ? :uncertain_significance : :benign
      end

      total = for_pathogenic - points(benign)
      return :pathogenic if total >= PATHOGENIC_POINTS
      return :likely_pathogenic if total >= LIKELY_PATHOGENIC_POINTS
      return :uncertain_significance if total >= 0
      return :likely_benign if total > BENIGN_POINTS

      :benign
    end

    # The sum ClinGen's scale reads, for one direction.
    def points(strengths) = strengths.sum { |strength| POINTS.fetch(strength) }

    private

    def prefix(code) = code.start_with?("PVS") ? "PVS" : code[0, 2]
  end
end
