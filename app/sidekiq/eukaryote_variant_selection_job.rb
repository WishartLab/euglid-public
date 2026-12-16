# Saved selections used to rebuild the whole result in the background. They are now
# filters the bioservice applies per request (EukaryoteVariantArtifacts), so there is
# nothing to build. This stays so a selection job queued before the change finishes
# quietly instead of dying on a missing class; remove it once no such job is queued.
class EukaryoteVariantSelectionJob
  include Sidekiq::Job
  sidekiq_options queue: :vcf_processing, retry: false

  def perform(_selection_id); end
end
