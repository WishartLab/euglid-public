# Thin wrapper over BioServiceClient for the annotation endpoints.
#
# Separate from BioServiceClient itself so the annotation timeout can differ: a
# 5,000-locus batch runs ANNOVAR over the whole batch and can legitimately take a
# few minutes, where the genome endpoints are interactive.
class PythonAnnotationClient
  class Error < StandardError; end

  # Generous because a batch shells out to perl. Still bounded — an unbounded wait
  # would hold a Sidekiq thread forever if the service wedged.
  ANNOTATE_TIMEOUT = 600
  HEALTH_TIMEOUT   = 30

  class << self
    def annotate(loci:, sources: nil, run_id: nil, assembly: nil, predictors: nil)
      payload = { loci: loci, run_id: run_id }
      payload[:sources] = sources if sources.present?
      payload[:assembly] = assembly if assembly.present?
      payload[:predictors] = predictors if predictors.present?
      BioServiceClient.post("/variants/annotate", payload, timeout: ANNOTATE_TIMEOUT, url: base_url)
    rescue BioServiceClient::Error => e
      raise Error, "annotation service failed: #{e.message}"
    end

    # What the service can annotate against, and why anything missing is missing.
    # Worth calling before a long run rather than discovering a gap batch by batch.
    def health
      BioServiceClient.get("/variants/health", timeout: HEALTH_TIMEOUT, url: base_url)
    rescue BioServiceClient::Error => e
      raise Error, "annotation service unreachable: #{e.message}"
    end

    # Where these two endpoints are served. VARIANT_ANNOTATION_URL moves them to a
    # dedicated host (docs/DEPLOYMENT.md, "Pipeline host"); unset, they
    # stay on the bioservice itself.
    #
    # Separate from BioServiceClient.pipeline_url because annotation sends its loci
    # in the request body and needs nothing from this host's filesystem, so it can
    # run on a host that does not mount the data directory. The batch pipelines
    # hand over paths and need a host that does.
    def base_url
      ENV["VARIANT_ANNOTATION_URL"].presence || BioServiceClient.base_url
    end
  end
end
