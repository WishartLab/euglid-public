class RegulatoryEnrichmentJob
  include Sidekiq::Job
  sidekiq_options queue: :genome_processing, retry: 1

  def perform(genome_id)
    genome = Genome.find_by(id: genome_id)
    return logger.error("Genome #{genome_id} not found") unless genome

    logger.info("Regulatory enrichment starting for genome=#{genome.accession_number}")
    stats = RegulatoryData::Ingester.new(genome: genome).run!
    logger.info(
      "Regulatory enrichment done genome=#{genome.accession_number} " \
      "inserted=#{stats.inserted} unresolved=#{stats.unresolved_source + stats.unresolved_target} " \
      "skipped_low=#{stats.low_confidence} per_source=#{stats.per_source.inspect}"
    )
  end
end
