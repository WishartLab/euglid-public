# One person in a run. Pedigree is optional: a singleton has one sample with role
# "proband"; a cohort has many with null roles. Roles are user-confirmed, never
# inferred from a filename.
class Sample < ApplicationRecord
  PROBAND = "proband".freeze
  MOTHER  = "mother".freeze
  FATHER  = "father".freeze
  SIBLING = "sibling".freeze
  OTHER   = "other".freeze
  PEDIGREE_ROLES = [ PROBAND, MOTHER, FATHER, SIBLING, OTHER ].freeze
  PARENT_ROLES   = [ MOTHER, FATHER ].freeze

  belongs_to :analysis_run
  has_many :variant_calls, dependent: :destroy

  validates :name,    presence: true
  validates :ordinal, presence: true, uniqueness: { scope: :analysis_run_id }
  validates :pedigree_role, inclusion: { in: PEDIGREE_ROLES }, allow_nil: true

  scope :proband, -> { where(pedigree_role: PROBAND) }
  scope :parents, -> { where(pedigree_role: PARENT_ROLES) }

  def parent?
    PARENT_ROLES.include?(pedigree_role)
  end
end
