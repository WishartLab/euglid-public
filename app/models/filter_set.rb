# A named, versioned, hashable filter definition — one pass of the cascade. The
# `definition` is an expression tree evaluated to SQL by FilterSetEvaluator (Stage
# B). Locked once a completed run has used it, so a published methodology cannot
# change under a result.
require "digest"
require "json"

class FilterSet < ApplicationRecord
  has_many :analysis_passes, dependent: :restrict_with_exception

  validates :name, presence: true
  validates :version, presence: true, uniqueness: { scope: :name }
  validates :definition, presence: true
  validates :definition_hash, presence: true

  before_validation :assign_definition_hash

  # A stable digest of the definition, independent of key ordering, so an identical
  # methodology hashes identically across runs.
  def self.hash_definition(definition)
    Digest::SHA256.hexdigest(canonicalize(definition).to_json)
  end

  # Recursively sort hash keys so semantically-equal trees canonicalize the same.
  def self.canonicalize(node)
    case node
    when Hash  then node.keys.map(&:to_s).sort.to_h { |k| [ k, canonicalize(node[k] || node[k.to_sym]) ] }
    when Array then node.map { |n| canonicalize(n) }
    else node
    end
  end

  private

  def assign_definition_hash
    self.definition_hash = self.class.hash_definition(definition) if definition.present?
  end
end
