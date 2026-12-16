# Selects the reference for submissions parked on the retired confirmation gate.
#
# Until 2026-11-18 a browser FASTA submission paused after ranking until its
# user chose a reference. The top candidate is now selected as soon as the
# ranking arrives (ReferenceSelection). A job parked before that deploy still
# holds its ranking and its upload, with nobody left to act on it, so this
# selects its top candidate the same way. Scheduled every ten minutes in
# config/initializers/sidekiq.rb; once no parked job is left it finds nothing,
# and it can then be deleted.
class SelectParkedReferencesJob
  include Sidekiq::Job
  sidekiq_options queue: :low, retry: 0

  def perform
    selected = 0
    Job.awaiting_confirmation.find_each do |job|
      ReferenceSelection.new(job, "candidates" => job.match_candidates).select!
      selected += 1
    rescue => e
      # One unreadable row must not hold up the rest.
      logger.error("Could not select a reference for parked job #{job.job_id}: #{e.class}: #{e.message}")
    end

    logger.info("Selected references for #{selected} parked submission(s)") if selected.positive?
  end
end
