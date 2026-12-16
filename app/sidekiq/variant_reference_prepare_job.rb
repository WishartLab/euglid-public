class VariantReferencePrepareJob
  include Sidekiq::Job
  sidekiq_options queue: :genome_processing_bulk, retry: 1

  def perform(bundle_id)
    bundle = VariantReferenceBundle.find(bundle_id)
    return if bundle.digest.present?

    bundle.update!(status: "building", error_message: nil)
    VariantReferenceRequest.where(genome_id: bundle.genome_id, status: "requested").update_all(status: "building")
    if bundle.preparation["source"] == "ncbi"
      imported = BioServiceClient.import_variant_reference(bundle)
      raise BioServiceClient::Error, imported["error"] unless imported["success"]

      # Whether the EVA catalogue asked for was attached, kept apart from the
      # build's own metadata so that a retry of the build still has it.
      bundle.update!(annotation_release: imported.fetch("annotation_release"),
                     preparation: imported.fetch("preparation"),
                     metadata: bundle.metadata.merge("known_variants" => imported["known_variants"]).compact)
      genome = bundle.genome
      genome.with_lock do
        genome.update!(genome_name: genome.genome_name.presence || bundle.preparation.fetch("organism"),
                       organism_id: genome.organism_id || bundle.preparation.fetch("taxonomy_id"))
      end
    end
    result = BioServiceClient.prepare_variant_reference(bundle)
    raise BioServiceClient::Error, result["error"] unless result["success"]

    bundle.update!(status: "ready", manifest_path: result.fetch("manifest_path"), digest: result.fetch("digest"),
                   metadata: bundle.metadata.slice("known_variants").merge(result.fetch("metadata")))
    VariantReferenceRequest.where(genome_id: bundle.genome_id).update_all(status: "fulfilled")
  rescue => e
    bundle&.update!(status: "failed", error_message: e.message.truncate(1000))
    # Back in the queue an administrator reads, rather than left "building".
    VariantReferenceRequest.where(genome_id: bundle.genome_id, status: "building").update_all(status: "requested") if bundle
    raise
  end
end
