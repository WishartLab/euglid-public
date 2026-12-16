class VariantReferenceBundle < ApplicationRecord
  belongs_to :genome
  has_many :jobs, dependent: :restrict_with_error

  validates :assembly_accession, :annotation_release, presence: true
  validates :status, inclusion: { in: %w[preparing building ready failed retired] }
  validate :matches_genome
  validate :immutable_reference, on: :update

  scope :ready, -> { where(status: "ready") }
  scope :listed, -> { where.not(status: "retired") }

  # A run of accessions in parentheses, as an EVA source built from another version
  # of the assembly listed the sequences the two share before the build counted them.
  SHARED_LIST = /\((?:[A-Z]{1,6}_?\d+\.\d+, ){12,}[A-Z]{1,6}_?\d+\.\d+\)/

  def available?
    status == "ready" && usable?
  end

  def usable?
    %w[ready retired].include?(status) && digest.present? && manifest_path.present? && File.file?(manifest_path)
  end

  # What the submission form lists for each bundle. The build's per-contig
  # genetic codes are counted, not listed: goat's map alone was 897 KB, and the
  # form lists every bundle at once (variants:references:add_all builds one for
  # every complete genome).
  def public_metadata
    validation = metadata["validation"]
    if validation.is_a?(Hash) && validation["genetic_codes"].is_a?(Hash)
      validation = validation.merge("genetic_codes" => validation["genetic_codes"].values.tally)
    end
    metadata.slice("organism", "taxonomy_id", "annotation_provider", "contig_count")
            .merge("sources" => public_sources, "validation" => validation).compact
            .merge(genome_names)
            .merge("id" => id, "assembly_accession" => assembly_accession,
                   "annotation_release" => annotation_release, "status" => status,
                   "available" => available?, "digest" => digest)
  end

  private

  # The names the genome search answers to (genomes:refresh_other_names), so the
  # form finds pea by "pea" and "Pisum sativum" although its bundle's organism is
  # Lathyrus oleraceus. Empty keys are left out to keep the list small.
  def genome_names
    return {} unless genome

    other = genome.other_names.to_s.lines.map(&:strip).reject(&:blank?).uniq
    { "common_name" => genome.common_name.presence, "species" => genome.species.presence,
      "other_names" => other.presence }.compact
  end

  def matches_genome
    if genome && assembly_accession != genome.accession_number
      errors.add(:assembly_accession, "must match the selected genome exactly")
    end
  end

  def immutable_reference
    return unless digest_in_database.present?
    if %w[genome_id assembly_accession annotation_release digest preparation metadata].any? { |name| will_save_change_to_attribute?(name) }
      errors.add(:base, "Published reference bundles are immutable; prepare a new bundle")
    end
  end

  # Each source as the form shows it. Goat's EVA description (bundle 62) named all
  # 8,340 shared sequences, 134 KB; the form gets their count, as new builds write it.
  def public_sources
    return unless metadata.key?("sources")
    Array(metadata["sources"]).map do |source|
      next source unless source.is_a?(Hash) && source["description"].is_a?(String)
      source.merge("description" => source["description"].gsub(SHARED_LIST) do |list|
        "(#{ActiveSupport::NumberHelper.number_to_delimited(list.count(",") + 1)} sequences)"
      end)
    end
  end
end
