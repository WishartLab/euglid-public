# Shared by result shells and export receipts, including historical human jobs.
module VariantResearchUse
  HUMAN = "For research use only. Suggested ACMG/AMP criteria are not a clinical classification; only a human reviewer confirms a class.".freeze
  EUKARYOTE = "For research use only. SnpEff impact describes a predicted consequence, not a clinical classification.".freeze

  # The licensing position (X6). Several human sources are licensed for
  # non-commercial use only, so the human workbench says so wherever it says it
  # is for research use, and /citations lists each source's terms.
  TERMS = "EUGLID Variants is for academic and non-commercial research. dbNSFP and the predictors it " \
          "carries, ANNOVAR, CADD and SpliceAI's precomputed scores are licensed for non-commercial use; " \
          "commercial use needs a licence from each provider.".freeze
  TERMS_PATH = "/citations#variant-terms".freeze
end
