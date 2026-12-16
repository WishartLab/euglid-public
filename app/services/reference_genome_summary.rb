# Builds the compact reference-genome payload shown while a submitted FASTA is
# being compared. Most fields come from the already-persisted Genome row; the
# bioservice adds NCBI chromosome labels once it prepares the minimap2 target.
class ReferenceGenomeSummary
  ANIMAL_KINGDOM_PATTERN = /animal|metazoa/i
  SEX_CHROMOSOME_LABELS = %w[X Y Z W].freeze
  MITOCHONDRIAL_LABELS = %w[M MT MITO MITOCHONDRION MITOCHONDRIAL].freeze

  def self.for_accession(accession)
    genome = Genome.find_by(accession_number: accession)
    return { "accession" => accession } unless genome

    {
      "accession" => genome.accession_number,
      "common_name" => genome.common_name,
      "scientific_name" => genome.species.presence || genome.genome_name,
      # The full name ("Saccharomyces cerevisiae S288C"), from which the
      # results page reads the strain.
      "genome_name" => genome.genome_name,
      "sequence_length" => genome.sequence_length.to_i,
      "chromosome_count" => genome.chromosome_count.presence || genome.chromosomes.count,
      # Genome#genes is the association; the NCBI summary count lives in the
      # same-named database column and is authoritative when present.
      "gene_count" => genome.read_attribute(:genes).presence || genome.genes.count,
      "kingdom" => genome.kingdom
    }.compact
  end

  def self.for_job(job)
    accession = job.result_accession.presence || job.reference_accession
    return nil if accession.blank?

    details = for_accession(accession).merge((job.reference_details || {}).stringify_keys)
    chromosome_names = Array(details["chromosome_names"]).filter_map(&:presence).map(&:to_s)
    chosen_candidate = Array(job.match_candidates).find { |item| item["accession"] == accession }

    details.merge(
      "chromosome_details_ready" => details.key?("chromosome_names"),
      "weak_match" => chosen_candidate && chosen_candidate["above_threshold"] == false,
      "sex_chromosomes" => sex_chromosomes(details["kingdom"], chromosome_names),
      "mitochondrial_chromosomes" => mitochondrial_chromosomes(chromosome_names)
    ).except("chromosome_names", "kingdom")
  end

  def self.sex_chromosomes(kingdom, chromosome_names)
    # Roman-numeral chromosomes in fungi include X, so an X/Y/Z/W label is
    # only safe to call a sex chromosome for an animal/metazoan reference.
    return [] unless kingdom.to_s.match?(ANIMAL_KINGDOM_PATTERN)

    chromosome_names.select { |name| SEX_CHROMOSOME_LABELS.include?(name.upcase) }
  end

  def self.mitochondrial_chromosomes(chromosome_names)
    chromosome_names.select do |name|
      normalized = name.upcase.sub(/^CHR/, "")
      MITOCHONDRIAL_LABELS.include?(normalized) || normalized.start_with?("MITO")
    end
  end

  private_class_method :sex_chromosomes, :mitochondrial_chromosomes
end
