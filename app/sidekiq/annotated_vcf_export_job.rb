# Builds a run's annotated VCF in the background (X7). A candidate list takes
# seconds, a whole trio several minutes, and neither belongs inside a request.
class AnnotatedVcfExportJob
  include Sidekiq::Job
  sidekiq_options queue: :low, retry: 1

  def perform(run_id, scope)
    run = AnalysisRun.find_by(id: run_id)
    return if run.nil?

    export = AnnotatedVcfExport.new(run, scope: scope)
    return if export.ready?

    export.build!
  rescue AnnotatedVcfExport::Unavailable => e
    Rails.logger.info("AnnotatedVcfExportJob: run #{run_id} #{scope}: #{e.message}")
  end
end
