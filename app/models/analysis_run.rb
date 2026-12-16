# One per variant submission (VCF or annotated table). Holds the reproducibility
# receipt (assembly, provider, tool versions) and the study design, which gates
# what inheritance analysis is possible. See VARIANT_PIPELINE.md.
class AnalysisRun < ApplicationRecord
  # Study designs. Drives capability gating the way assembly drives it elsewhere.
  SINGLETON       = "singleton".freeze
  DUO             = "duo".freeze
  TRIO            = "trio".freeze
  QUAD            = "quad".freeze
  EXTENDED_FAMILY = "extended_family".freeze
  COHORT          = "cohort".freeze
  SITES_ONLY      = "sites_only".freeze
  STUDY_DESIGNS   = [ SINGLETON, DUO, TRIO, QUAD, EXTENDED_FAMILY, COHORT, SITES_ONLY ].freeze

  # Which producer filled this run.
  PROVIDER_NATIVE   = "euglid_native".freeze
  PROVIDER_EXTERNAL = "external_table".freeze
  PROVIDERS         = [ PROVIDER_NATIVE, PROVIDER_EXTERNAL ].freeze

  FULL_INHERITANCE_DESIGNS = [ TRIO, QUAD, EXTENDED_FAMILY ].freeze
  SEGREGATION_DESIGNS      = [ QUAD, EXTENDED_FAMILY ].freeze

  belongs_to :job
  belongs_to :annotation_profile, optional: true

  has_many :samples,          dependent: :destroy
  has_many :variant_calls,    dependent: :destroy
  has_many :run_variants,     dependent: :destroy
  has_many :allele_annotations, dependent: :destroy
  has_many :analysis_passes,  dependent: :destroy
  # The reviewers' research report on this run, with every version of it.
  has_one :case_report, dependent: :destroy
  has_many :alleles, through: :run_variants

  validates :assembly_accession,  presence: true
  validates :annotation_provider, inclusion: { in: PROVIDERS }
  validates :study_design,        inclusion: { in: STUDY_DESIGNS }

  # --- Capability gating (consumed by the capabilities API and the UI) ----------

  # Full inheritance: de novo, maternal/paternal, hom-recessive, compound het.
  def supports_full_inheritance?
    FULL_INHERITANCE_DESIGNS.include?(study_design)
  end

  # Partial inheritance: a duo can only say "from / not from the tested parent".
  def supports_partial_inheritance?
    study_design == DUO
  end

  # De novo requires both parents. Never true for a duo (the variant may come from
  # the untested parent) or a singleton.
  def supports_de_novo?
    supports_full_inheritance?
  end

  def supports_segregation?
    SEGREGATION_DESIGNS.include?(study_design)
  end

  def genotypes_available?
    study_design != SITES_ONLY
  end

  def carries_field?(name)
    available_fields.include?(name.to_s)
  end

  # The capability descriptor served to the UI so filter controls are never offered
  # for something this run cannot support.
  def capabilities
    {
      study_design: study_design,
      joint_called: joint_called,
      genotypes: genotypes_available?,
      inheritance: supports_full_inheritance? ? "full" : (supports_partial_inheritance? ? "partial" : "none"),
      de_novo: supports_de_novo?,
      segregation: supports_segregation?,
      available_fields: available_fields
    }
  end
end
