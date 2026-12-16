# One ClinVar missense variant, as the residue it changes (E4).
#
# **Only classified rows are stored.** Of 2,614,509 clean missense rows in the
# GRCh38 half of `variant_summary`, 2,138,443 are "Uncertain significance" — and
# no rule reads them. PS1 asks for a known pathogenic change, PM5 for a pathogenic
# change at the same residue, PM1's hot-spot half for pathogenic density without
# benign variation. A VUS at the residue supports none of the three, so loading
# 2.1M rows nothing consults would be storage for its own sake. The loader reports
# how many it skipped, so the number stays visible.
class ClinvarProteinChange < ApplicationRecord
  PATHOGENIC        = "pathogenic".freeze
  LIKELY_PATHOGENIC = "likely_pathogenic".freeze
  BENIGN            = "benign".freeze
  LIKELY_BENIGN     = "likely_benign".freeze
  # Kept rather than dropped: a residue whose variants ClinVar's submitters
  # disagree about is not a residue with "no benign variation", and PM1 has to be
  # able to see that.
  CONFLICTING       = "conflicting".freeze
  CLASSIFICATIONS = [ PATHOGENIC, LIKELY_PATHOGENIC, BENIGN, LIKELY_BENIGN, CONFLICTING ].freeze

  PATHOGENIC_SIDE = [ PATHOGENIC, LIKELY_PATHOGENIC ].freeze
  BENIGN_SIDE     = [ BENIGN, LIKELY_BENIGN ].freeze

  validates :gene_symbol, :ref_aa, :alt_aa, :classification, presence: true
  validates :classification, inclusion: { in: CLASSIFICATIONS }

  scope :at_residue, ->(symbol, position) {
    where(gene_symbol: symbol.to_s.upcase, protein_position: position)
  }
  scope :pathogenic_side, -> { where(classification: PATHOGENIC_SIDE) }
  scope :benign_side, -> { where(classification: BENIGN_SIDE) }

  # ClinVar's `ClinicalSignificance` is free-ish text with a dozen shapes. Mapped
  # to the five terms the rules read, and nil for anything that is neither — "not
  # provided", "drug response", "risk factor" and the rest say nothing about
  # whether a missense change damages the protein.
  def self.normalize(significance)
    text = significance.to_s.downcase
    return CONFLICTING if text.include?("conflicting")
    # Order matters: "Pathogenic/Likely pathogenic" must not be read as benign
    # because it contains neither word, and "Likely pathogenic" must be checked
    # before the bare "pathogenic" substring it contains.
    return LIKELY_PATHOGENIC if text.match?(/\Alikely pathogenic\z/)
    return PATHOGENIC if text.match?(/\A(pathogenic|pathogenic\/likely pathogenic)\z/)
    return LIKELY_BENIGN if text.match?(/\Alikely benign\z/)
    return BENIGN if text.match?(/\A(benign|benign\/likely benign)\z/)

    nil
  end

  def pathogenic_side? = PATHOGENIC_SIDE.include?(classification)
  def benign_side? = BENIGN_SIDE.include?(classification)

  def change = "p.#{ref_aa}#{protein_position}#{alt_aa}"

  def to_payload
    {
      "variation_id" => variation_id, "change" => change,
      "classification" => classification, "significance" => clinvar_significance,
      "stars" => review_stars, "transcript" => transcript
    }
  end
end
