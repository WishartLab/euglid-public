class Genome < ApplicationRecord
  has_many :variant_reference_bundles, dependent: :restrict_with_error
  has_one :variant_reference_request, dependent: :destroy
  has_many :chromosomes,       dependent: :destroy
  has_many :genes,             dependent: :destroy
  has_many :transcripts,       dependent: :destroy
  has_many :metabolomes,       dependent: :destroy
  has_many :metabolites,       through: :metabolomes
  has_many :gene_interactions, dependent: :destroy

  validates :accession_number, presence: true, uniqueness: true

  # Every genome the site still offers: all but those retired by
  # genomes:sync_reference_list. A retired genome's direct link still opens.
  scope :not_suppressed, -> { where("status IS DISTINCT FROM ?", GenomeSuppression::STATUS) }

  # NCBI's synonyms and other common names (genomes:refresh_other_names).
  def other_names_list
    other_names.to_s.split("\n").map(&:strip).reject(&:blank?)
  end

  def to_s
    "#{genome_name} (#{accession_number})"
  end

  # The single source of truth for "is this genome done." There is no separate
  # per-stage status — a genome is complete iff it's marked complete, has its
  # chromosome and gene rows, no detected sequence-integrity failure, and all
  # three artifact files exist on disk. Legacy unknown manifests remain readable.
  # `add_reference_genome!` uses this to skip a genome that's already built, so
  # a bulk run can be retried without re-downloading every accession.
  #
  #   * status == "complete"          (set last, after rows are persisted)
  #   * at least one Chromosome row    (assembled genomes always have these)
  #   * at least one Gene row
  #   * cgview / similarity / sourmash paths reference files that exist on disk
  #     (paths live on the genome row's *_path columns, set during ingest).
  def pipeline_complete?
    status == "complete" &&
      chromosomes.exists? &&
      genes.exists? &&
      ReferenceGenomeIntegrity.new(self).audit(check_artifacts: true)["reference_integrity"] != "failed" &&
      %i[cgview_json_path similarity_tsv_path sourmash_signature_path].all? do |attr|
        path = self[attr]
        path.present? && File.exist?(path.to_s)
      end
  end

  # True once `rake genomes:gene_structures` has loaded this genome's GFF3
  # exon/intron structure. Not part of `pipeline_complete?`: the enrichment is
  # an additive pass, and a genome without it is still a fully built reference.
  def gene_structures?
    transcripts.exists?
  end

  # True once the NCBI assembly report has been recorded on this row — by the
  # reference build (from 2026-09-18) or by `rake genomes:assembly_metadata`
  # for genomes built before then. `{}` counts: the report was read and had
  # nothing; only NULL means never fetched.
  def assembly_metadata?
    !assembly_stats.nil?
  end

  # True when every persisted contig carries its sequence-report name. Used
  # with `assembly_metadata?` to decide whether the backfill still has work.
  def chromosome_names?
    chromosomes.exists? && !chromosomes.where(name: nil).exists?
  end
end
