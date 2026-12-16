# ClinVar reference variants (curated knowledge base; not user submissions).
#
# ClinVar's CLNSIG (`clinical_significance`) is free text that combines multiple
# interpretations with `/`, `,`, `|` or `&` (e.g. "Benign/Likely_benign",
# "Pathogenic/Likely_pathogenic", "Conflicting_interpretations_of_pathogenicity")
# and writes multiword tokens with underscores. That makes a strict ActiveRecord
# `enum` the wrong tool — there is no fixed, single-valued domain. Instead we
# expose **scopes** for the common buckets and **predicate helpers** that mirror
# the bioservice classifier (`bioservice/services/significance.py`) token-for-token,
# so Rails and the pipeline agree on what counts as "significant".
class ClinvarVariant < ApplicationRecord
  validates :variation_id, presence: true, uniqueness: true
  validates :chrom, :pos, :ref, :alt, :clinical_significance, presence: true

  # --- Significance vocabulary (mirrors significance.py) ---------------------
  # Tokens that, on their own, mean "not worth surfacing on the map".
  BENIGN_TOKENS = [ "benign", "likely benign" ].freeze
  # Tokens carrying no actionable interpretation; ignored when deciding
  # significance (a value made up only of these is not significant).
  NO_INFO_TOKENS = [
    "", ".", "not provided", "other", "association not found",
    "no classification provided", "no classifications from unflagged records"
  ].freeze
  # CLNSIG combines interpretations with these separators (NOT "_", which is part
  # of a single token like "likely_benign").
  SIGNIFICANCE_SEPARATORS = %r{[/,|&]+}

  # Postgres case-insensitive regex matching a value composed *only* of benign /
  # no-information tokens (joined by the separators above) — i.e. "not
  # significant". Used by the SQL scopes; the Ruby predicates remain the
  # authoritative per-record decision.
  NOT_SIGNIFICANT_SQL_RE =
    '^\s*(\.|benign|likely[ _]benign|not[ _]provided|other)' \
    '(\s*[/,|&]\s*(\.|benign|likely[ _]benign|not[ _]provided|other))*\s*$'

  # ClinVar review status → gold-star rating (key normalized: downcased, runs of
  # space/underscore collapsed to a single space).
  REVIEW_STATUS_STARS = {
    "practice guideline" => 4,
    "reviewed by expert panel" => 3,
    "criteria provided multiple submitters no conflicts" => 2,
    "criteria provided single submitter" => 1,
    "criteria provided conflicting classifications" => 1,
    "criteria provided conflicting interpretations" => 1,
    "no assertion criteria provided" => 0,
    "no classification provided" => 0,
    "no classifications from unflagged records" => 0,
    "no assertion provided" => 0
  }.freeze

  # --- Significance scopes ---------------------------------------------------
  scope :significant, lambda {
    where.not(clinical_significance: [ nil, "" ])
      .where.not("clinical_significance ~* ?", NOT_SIGNIFICANT_SQL_RE)
  }
  scope :not_significant, lambda {
    where("clinical_significance IS NULL OR clinical_significance = '' " \
          "OR clinical_significance ~* ?", NOT_SIGNIFICANT_SQL_RE)
  }
  scope :pathogenic,        -> { where("clinical_significance ~* ?", "(^|[/,|&_[:space:]])pathogenic") }
  scope :likely_pathogenic, -> { where("clinical_significance ~* ?", "likely[ _]pathogenic") }
  scope :benign,            -> { where("clinical_significance ~* ?", "(^|[/,|&_[:space:]])benign") }
  scope :uncertain,         -> { where("clinical_significance ~* ?", "uncertain") }
  scope :conflicting,       -> { where("clinical_significance ~* ?", "conflicting") }
  scope :drug_response,     -> { where("clinical_significance ~* ?", "drug[ _]response") }
  scope :risk_factor,       -> { where("clinical_significance ~* ?", "risk[ _]factor") }

  # --- Review-status scopes --------------------------------------------------
  scope :reviewed_by_expert_panel, -> { where("review_status ~* ?", "reviewed[ _]by[ _]expert[ _]panel") }
  scope :practice_guideline,       -> { where("review_status ~* ?", "practice[ _]guideline") }
  scope :criteria_provided,        -> { where("review_status ~* ?", "criteria[ _]provided") }

  # --- Locator scopes --------------------------------------------------------
  scope :for_position, ->(chrom, pos) { where(chrom: chrom, pos: pos) }
  scope :for_allele,   ->(chrom, pos, ref, alt) { where(chrom: chrom, pos: pos, ref: ref, alt: alt) }

  # --- Tier 1 enrichment scopes (variant_summary.txt) ------------------------
  scope :for_gene,           ->(symbol) { where(gene_symbol: symbol) }
  scope :somatic,            -> { where.not(somatic_clinical_impact: [ nil, "" ]) }
  scope :oncogenic,          -> { where.not(oncogenicity_classification: [ nil, "" ]) }
  scope :germline_pathogenic, lambda {
    where("germline_classification ~* ?", "(^|[/,|&_[:space:]])pathogenic")
  }
  # Variants whose conditions include a trait with the given ontology xref,
  # e.g. for_condition_xref("MONDO", "MONDO:0013342").
  scope :for_condition_xref, lambda { |db, id|
    where("conditions @> ?", [ { xrefs: [ { db: db, id: id } ] } ].to_json)
  }
  # Variants enriched from variant_summary (have a structured gene symbol).
  scope :enriched, -> { where.not(gene_symbol: nil) }

  # --- Tier 1 instance helpers -----------------------------------------------
  # Human-readable list of condition names attached by enrichment.
  def condition_names
    Array(conditions).filter_map { |c| c["name"].presence }
  end

  # True when this record carries any non-germline classification.
  def somatic_or_oncogenic?
    somatic_clinical_impact.present? || oncogenicity_classification.present?
  end

  # --- Class helpers (token logic, mirrors significance.py) ------------------
  # Split a CLNSIG string into normalized tokens (lowercased, "_"→" ", trimmed).
  def self.significance_tokens(value)
    return [] if value.blank?

    value.to_s.split(SIGNIFICANCE_SEPARATORS).map { |t| t.strip.downcase.tr("_", " ").strip }
  end

  # True when a CLNSIG string should be surfaced on the map by default.
  # Pure-benign and no-information values return false.
  def self.significant_clnsig?(value)
    meaningful = significance_tokens(value).reject { |t| NO_INFO_TOKENS.include?(t) }
    return false if meaningful.empty?

    meaningful.any? { |t| BENIGN_TOKENS.exclude?(t) }
  end

  # Short, extensible reason tag, e.g. "clinvar:Pathogenic". "" when not significant.
  def self.significance_reason(value)
    significant_clnsig?(value) ? "clinvar:#{value}" : ""
  end

  # --- Instance predicates ---------------------------------------------------
  def significant?
    self.class.significant_clnsig?(clinical_significance)
  end

  def benign?
    meaningful = self.class.significance_tokens(clinical_significance)
                     .reject { |t| NO_INFO_TOKENS.include?(t) }
    meaningful.any? && meaningful.all? { |t| BENIGN_TOKENS.include?(t) }
  end

  def significance_reason
    self.class.significance_reason(clinical_significance)
  end

  # ClinVar gold-star rating (0–4) for this record's review status; nil if unknown.
  # Normalize punctuation/underscores to single spaces so e.g.
  # "criteria_provided,_single_submitter" → "criteria provided single submitter".
  def review_stars
    key = review_status.to_s.downcase.gsub(/[^a-z0-9]+/, " ").strip
    REVIEW_STATUS_STARS[key]
  end

  def to_s
    "ClinVar #{variation_id}: #{chrom}:#{pos} #{ref}>#{alt} (#{clinical_significance})"
  end
end
