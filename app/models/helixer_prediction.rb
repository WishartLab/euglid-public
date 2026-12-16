# Helixer's de novo gene prediction for one FASTA submission
# (docs/FASTA_PIPELINE.md, "Helixer gene prediction").
#
# It runs only where transfer alone falls short: when the selected reference is
# below RUN_BELOW_ANI by its ANI estimate, or too distant to have one. It starts
# when the reference is selected, beside the comparison, and ends on its own:
# the job completes with the transferred genes, and the predictions are added
# when Helixer has finished. `state` is what the results page shows:
#
#   not_needed   the reference is close enough that Helixer is not run (`reason`)
#   declined     Helixer would run, but the submitter asked on the form that the
#                genome not be sent to Hugging Face (jobs.helixer_opt_out)
#   running      on its way: queued by the Helixer service or running as a
#                Hugging Face Job, or waiting for the comparison's results to
#                add the predictions to (`step`)
#   completed    predictions added (helixer.json and the other files exist)
#   unavailable  no Helixer model fits the reference's lineage, or the Helixer
#                service is not configured or has no Hugging Face account
#                (`reason`)
#   failed       Helixer, or adding its predictions, did not finish (`reason`);
#                the transferred results stand
#   cancelled    the submission was cancelled
#
# The upload has two readers, the comparison and Helixer, and whichever stops
# reading it last reclaims it: `comparison_released_at` records that the
# comparison has, under this row's lock.
class HelixerPrediction < ApplicationRecord
  STATES = %w[running completed not_needed declined unavailable failed cancelled].freeze
  RUNNING = "running".freeze
  # The estimated identity (ANI) to the reference from which Helixer is not run:
  # the point below which matching already ranks references by their proteins
  # (bioservice/config.py, protein_tier_below_ani), and where adding Helixer's
  # genes stops paying (docs/FASTA_PIPELINE.md, "Helixer by distance").
  RUN_BELOW_ANI = 0.90
  # Files of a completed prediction, beside the upload.
  ARTIFACTS = %w[helixer.gff3 helixer.run.json helixer.json helixer.cgview.json gene_models.gff3].freeze

  belongs_to :job

  validates :state, inclusion: { in: STATES }
  validates :lineage, inclusion: { in: HelixerLineage::MODELS }, allow_nil: true

  scope :active, -> { where(state: RUNNING) }

  def active? = state == RUNNING
  def completed? = state == "completed"

  # Called as the reference is selected (JobResultFinalizer). Creates the row,
  # deciding at once when Helixer is not needed or cannot run, and queues the
  # prediction. Never raises: Helixer must not stand in the way of the comparison.
  def self.start!(job)
    prediction = create_or_find_by!(job: job) do |record|
      ani = reference_ani(job)
      if ani && ani >= RUN_BELOW_ANI
        record.assign_attributes(state: "not_needed", reason: not_needed_reason(ani), finished_at: Time.current)
        next
      end

      choice = HelixerLineage.for(Genome.find_by(accession_number: job.result_accession))
      record.assign_attributes(lineage: choice.model, lineage_basis: choice.basis)
      if !choice.supported?
        record.assign_attributes(state: "unavailable", reason: choice.reason, finished_at: Time.current)
      elsif job.helixer_opt_out?
        record.assign_attributes(state: "declined", finished_at: Time.current,
                                 reason: "The submitter asked that this genome not be sent to Hugging Face, where Helixer runs")
      elsif BioServiceClient.helixer_url.nil?
        record.assign_attributes(state: "unavailable", finished_at: Time.current,
                                 reason: "Helixer is not set up on this server yet",
                                 error_detail: "HELIXER_SERVICE_URL is not set")
      else
        record.step = "Waiting to start"
      end
    end
    HelixerPredictionJob.perform_async(job.job_id) if prediction.active? && prediction.previously_new_record?
    prediction
  rescue => e
    Rails.logger.error("Helixer for #{job.job_id} could not be started: #{e.class}: #{e.message}")
    failed_to_start(job, e)
  end

  # The selected reference's ANI estimate, 0 to 1. Nil when matching withheld it,
  # sharing too few k-mers to estimate one, or recorded none: Helixer then runs.
  def self.reference_ani(job)
    chosen = Array(job.match_candidates).find { |item| item["accession"] == job.result_accession }
    ani = chosen && chosen["estimated_ani"]
    ani if ani.is_a?(Numeric)
  end

  def self.not_needed_reason(ani)
    format("Your genome is about %.1f%% identical to its reference (estimated), and EUGLID runs Helixer only below " \
           "%d%% or when the reference is too distant to estimate; closer than that, adding its genes usually " \
           "lowered accuracy in EUGLID's benchmark", ani * 100, RUN_BELOW_ANI * 100)
  end
  private_class_method :reference_ani, :not_needed_reason

  # The row says Helixer could not be started, so the page does not read the
  # result as one from before Helixer ran. Never raises either.
  def self.failed_to_start(job, error)
    detail = "#{error.class}: #{error.message}".truncate(1000)
    prediction = find_by(job: job)
    if prediction
      prediction.finish!("failed", reason: "Helixer could not be started", error_detail: detail)
      prediction
    else
      create!(job: job, state: "failed", reason: "Helixer could not be started", error_detail: detail,
              finished_at: Time.current)
    end
  rescue => e
    Rails.logger.error("Helixer for #{job.job_id}: not even its failure could be recorded: #{e.message}")
    nil
  end

  # Ends a running prediction once; nil when it had already ended (a repeated
  # check or a late answer). Otherwise whether the comparison has stopped
  # reading the upload, so the caller can reclaim it.
  def finish!(state, **attributes)
    with_lock do
      return nil unless active?

      update!(state: state, finished_at: Time.current, step: nil, queue_ahead: nil, **attributes)
      comparison_released_at.present?
    end
  end

  # The comparison has stopped reading the upload. True when nothing else
  # holds it: no prediction, or one that has ended.
  def self.comparison_released!(job)
    prediction = job.helixer_prediction
    return true unless prediction

    prediction.with_lock do
      prediction.update!(comparison_released_at: Time.current) unless prediction.comparison_released_at
      !prediction.active?
    end
  end

  # Records a host that did not answer; true once it has not answered for
  # longer than HELIXER_UNREACHABLE_HOURS (default 48), when to give up.
  def unreachable!
    update!(unreachable_since: Time.current) unless unreachable_since
    unreachable_since < self.class.unreachable_limit.ago
  end

  def reachable!
    update!(unreachable_since: nil) if unreachable_since
  end

  WORKERS = %w[HelixerPredictionJob HelixerPollJob HelixerCancelJob].freeze

  # Sidekiq's death handler (config/initializers/sidekiq.rb): a Helixer worker
  # out of retries ends its prediction, so it never stays running and holds
  # the upload. The job itself is not touched.
  def self.worker_died!(job_hash, error = nil)
    return unless WORKERS.include?(job_hash["class"].to_s)

    job = Job.find_by(job_id: Array(job_hash["args"]).first)
    return unless job&.helixer_prediction

    detail = "#{job_hash['class']}: #{error&.class}: #{error&.message}".truncate(1000)
    if job.cancelled?
      released = job.helixer_prediction.finish!("cancelled", reason: "The submission was cancelled",
                                                             error_detail: detail)
      JobArtifacts.remove!(job) if released
    else
      HelixerPollJob.finish(job, "failed", reason: "Helixer's progress could not be followed", error_detail: detail)
    end
  end

  def self.unreachable_limit = ENV.fetch("HELIXER_UNREACHABLE_HOURS", 48).to_f.hours
  # A run on the GPU longer than this (default 48 h) is stopped and failed.
  def self.max_run = ENV.fetch("HELIXER_MAX_RUN_HOURS", 48).to_f.hours

  # What GET /api/jobs/:id says about it, for the results page.
  def status_json
    {
      status: state, reason: reason, step: step, queue_ahead: queue_ahead,
      lineage: lineage, lineage_basis: lineage_basis, summary: summary.presence,
      run: run_summary, running_since: running_since&.iso8601, finished_at: finished_at&.iso8601
    }
  end

  # The provenance the page shows; the whole of helixer.run.json is a download.
  def run_summary
    return nil if run.blank?

    {
      version: run.dig("build", "version"), commit: run.dig("build", "commit"),
      image: run.dig("build", "image"), wrapper_sha256: run.dig("build", "wrapper_sha256"),
      model: run.dig("model", "path")&.then { |path| File.basename(path) }, model_sha256: run.dig("model", "sha256"),
      gpu: Array(run["gpu"]).map { |gpu| gpu["name"] }.compact.uniq.join(", ").presence,
      flavor: run.dig("hf", "flavor"), wall_seconds: run["wall_seconds"],
      extra_args: run.dig("parameters", "extra_args")
    }
  end
end
