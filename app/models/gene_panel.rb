# A named set of genes to prioritize by.
#
# Panels are versioned by rebuild rather than by a version column: `built_at` and
# `definition` together say what this panel is and when it was resolved, and a
# FilterSet referencing it by slug names a thing whose membership is a fact in the
# database rather than a query re-evaluated at filter time.
class GenePanel < ApplicationRecord
  SOURCE_MANUAL = "manual".freeze
  SOURCE_HPO    = "hpo".freeze
  SOURCES = [ SOURCE_MANUAL, SOURCE_HPO ].freeze

  has_many :gene_panel_members, dependent: :delete_all

  validates :slug, presence: true, uniqueness: true,
                   format: { with: /\A[a-z0-9][a-z0-9_]*\z/,
                             message: "must be lowercase alphanumeric with underscores" }
  validates :name, presence: true
  validates :source, inclusion: { in: SOURCES }

  scope :by_slug, ->(slugs) { where(slug: Array(slugs)) }

  def gene_symbols
    gene_panel_members.pluck(:gene_symbol)
  end
end
