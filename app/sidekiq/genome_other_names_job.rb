# Fetches the other names NCBI knows a newly built genome's organism by, so
# search finds it under a synonym or another common name. Queued after every
# reference build, beside RegulatoryEnrichmentJob.
class GenomeOtherNamesJob
  include Sidekiq::Job
  sidekiq_options queue: :genome_processing, retry: 2

  def perform(genome_id)
    genome = Genome.find_by(id: genome_id) or return

    GenomeOtherNames.new([ genome ]).changes.each { |changed, value| GenomeOtherNames.apply!(changed, value) }
  end
end
