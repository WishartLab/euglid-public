# Builds one candidate's variant model in the background (VariantModel). The
# bioservice takes seconds to a few minutes on the pipeline host, and a reviewer
# who asked is polling the card, so a failure is written for them to read
# (error.json) rather than retried silently; "Try again" queues it afresh.
class VariantModelJob
  include Sidekiq::Job
  sidekiq_options queue: :default, retry: 0

  def perform(run_id, allele_id)
    run = AnalysisRun.find_by(id: run_id)
    return if run.nil?

    VariantModel.new(run, allele_id).build!
  rescue VariantModel::Unavailable => e
    Rails.logger.info("VariantModelJob run #{run_id} allele #{allele_id}: #{e.message}")
  end
end
