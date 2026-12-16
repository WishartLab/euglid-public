# Site-level QC + derived state for one variant in one run. The "hot" row the filter
# passes query. Derived fields (inheritance, first_pass_ordinal) are stamped by the
# inheritance deriver and the pass runner in Stage B.
class RunVariant < ApplicationRecord
  # Inheritance labels. Degrade honestly with pedigree — a singleton is UNKNOWN,
  # never DE_NOVO; a duo is NOT_FROM_TESTED_PARENT, never DE_NOVO.
  DE_NOVO                 = "de_novo".freeze
  DE_NOVO_UNCONFIRMED     = "de_novo_unconfirmed".freeze   # parent was a no-call, not a confident hom-ref
  # Called de novo, but the reads fail slivar's de novo test (DenovoGateRunAnnotator):
  # a parent shows alt reads, the child's allele balance or a genotype quality is
  # off, or a person has too few reads. Kept and labelled, never dropped.
  DE_NOVO_LOW_SUPPORT     = "de_novo_low_support".freeze
  MATERNAL                = "maternal".freeze
  PATERNAL                = "paternal".freeze
  # Present in the proband and in >=1 parent, but parent-of-origin cannot be pinned:
  # the non-carrying parent is a no-call (not a confident hom-ref), or both parents
  # carry it. Honest degradation of maternal/paternal — never guess a transmitting parent.
  INHERITED               = "inherited".freeze
  HOM_RECESSIVE           = "hom_recessive".freeze
  X_LINKED                = "x_linked".freeze
  COMP_HET                = "comp_het".freeze
  FROM_TESTED_PARENT      = "inherited_from_tested_parent".freeze
  NOT_FROM_TESTED_PARENT  = "not_from_tested_parent".freeze
  UNKNOWN                 = "unknown".freeze
  INHERITANCE_LABELS = [
    DE_NOVO, DE_NOVO_UNCONFIRMED, DE_NOVO_LOW_SUPPORT, MATERNAL, PATERNAL, INHERITED, HOM_RECESSIVE, X_LINKED,
    COMP_HET, FROM_TESTED_PARENT, NOT_FROM_TESTED_PARENT, UNKNOWN
  ].freeze

  belongs_to :analysis_run
  belongs_to :allele

  validates :allele_id, uniqueness: { scope: :analysis_run_id }
  validates :inheritance, inclusion: { in: INHERITANCE_LABELS }, allow_nil: true

  # How trans was established for a compound het. Written by CompoundHetDeriver
  # into comp_het_status, beside rather than over the inheritance label.
  COMP_HET_TRANS_CONFIRMED = "trans_confirmed".freeze
  COMP_HET_TRANS_PHASED    = "trans_phased".freeze
  COMP_HET_UNPHASED        = "unphased".freeze
  COMP_HET_STATUSES = [ COMP_HET_TRANS_CONFIRMED, COMP_HET_TRANS_PHASED, COMP_HET_UNPHASED ].freeze
  # The two routes that actually prove opposite copies. An unphased pair is a
  # candidate; only these are a biallelic finding.
  COMP_HET_TRANS = [ COMP_HET_TRANS_CONFIRMED, COMP_HET_TRANS_PHASED ].freeze

  validates :comp_het_status, inclusion: { in: COMP_HET_STATUSES }, allow_nil: true

  scope :surfaced, -> { where.not(first_pass_ordinal: nil) }
  scope :compound_het, -> { where.not(comp_het_group: nil) }

  # The alleles worth the expensive per-allele evidence.
  #
  # ClinVar, gene evidence and the ACMG suggester are read only for candidates:
  # the cascade reads none of their fields, and the results page shows them only
  # for surfaced variants. Running them over every allele is what the pipeline's
  # own Phase 2 rule forbids -- "do not annotate 4.6M variants with everything,
  # enrich only the survivors" -- and on the reference trio it meant assessing
  # 5,279,525 alleles to display 2,312.
  #
  # Compound-het partners are in scope even when the cascade did not surface them.
  # If one half of a biallelic pair is a candidate and the other is not assessed,
  # the panel shows evidence for half a finding and hides the allele that makes it
  # recessive. On the reference trio that is 20,307 extra alleles -- the enrich
  # set is 20,863 against 5.28M, 253x smaller.
  scope :enrichment_candidates, -> {
    where(<<~SQL.squish)
      run_variants.first_pass_ordinal IS NOT NULL
      OR EXISTS (
        SELECT 1 FROM run_variants partner
        WHERE partner.analysis_run_id = run_variants.analysis_run_id
          AND partner.comp_het_group = run_variants.comp_het_group
          AND partner.first_pass_ordinal IS NOT NULL
      )
    SQL
  }
  scope :compound_het_trans, -> { where(comp_het_status: COMP_HET_TRANS) }
  # Variants surfaced by pass `ordinal` or an earlier one *of one cascade*.
  #
  # The template is not optional. A run can carry two cascades — a sequence one and
  # a copy-number one — and `first_pass_ordinal` counts within each. Ordinal 2 of
  # the SNV cascade and ordinal 2 of the CNV cascade are different passes over
  # different rows, so an ordinal on its own names neither. Filtering on it alone
  # silently unioned them, and the union looks exactly like a legitimate answer.
  scope :in_pass, ->(ordinal, template) {
    where("first_pass_ordinal <= ?", ordinal).where(first_pass_template: template)
  }
end
