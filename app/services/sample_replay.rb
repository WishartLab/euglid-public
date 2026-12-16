# A submission of an unchanged sample input is not run again.
#
# Each form offers a public sample (config/sample_inputs.yml, SampleInputs). One
# real run of each sample, made on production and marked with
# `rake samples:store JOB_ID=`, is its stored run: readable by anyone, kept past
# retention (PublicResults). A later submission whose file is that sample byte
# for byte (size, then sha256) and whose settings equal the stored run's gets a
# job of its own that shows the pipeline's stages for SECONDS and then opens the
# stored run. It never waits for a worker. The status page and the stored run's
# results page both say that this is a stored run and when it was computed.
#
# Anything else runs in full: another file, the sample with any setting changed
# (family roles, phenotype terms, reference or annotation sources), or a sample
# with no stored run yet. A real run of an unchanged sample still records
# input_sample, so it can be marked as the stored run.
class SampleReplay
  SECONDS = 15

  JOB_TYPES = { "fasta" => "file", "human_vcf" => "vcf_file", "eukaryote_vcf" => "eukaryote_vcf" }.freeze

  # The submission settings that change a result. The file is compared first.
  # A genome's helixer_opt_out is not one: the sample is too close to its
  # reference for Helixer to run, and a replay sends nothing anywhere.
  SETTINGS = {
    "fasta" => [],
    "human_vcf" => %w[pedigree_roles pedigree source_build filter_template phenotype_terms joint_called],
    "eukaryote_vcf" => %w[variant_reference_bundle_id eukaryote_options]
  }.freeze

  # The stages the status page shows while it replays, as the pipelines name them.
  STEPS = {
    "fasta" => [ "Checking the upload", "Ranking the references", "Aligning to the reference",
                 "Transferring the reference genes", "Writing the report" ],
    "human_vcf" => [ "Ingesting variants", "Annotating variants", "Deriving inheritance",
                     "Running filter passes", "Adding ClinVar, gene and ACMG evidence" ],
    "eukaryote_vcf" => [ "Checking variant reference", "Normalizing variants",
                         "Annotating with SnpEff", "Writing the result tables" ]
  }.freeze

  class NotStorable < StandardError; end

  class << self
    # The sample kind whose file `upload` is, byte for byte, for a submission of
    # `job_type`; nil for any other file. Only a file of a sample's exact size is
    # read for its checksum, so an ordinary upload costs a size comparison.
    def input_sample(upload, job_type:, samples: SampleInputs.new)
      size = upload.size
      entry = samples.entries.find { |e| JOB_TYPES[e.kind] == job_type.to_s && e.bytes == size }
      return nil unless entry

      path = upload.respond_to?(:tempfile) ? upload.tempfile.path : upload.path
      Digest::SHA256.file(path).hexdigest == entry.sha256 ? entry.kind : nil
    end

    def stored_run(kind)
      Job.find_by(input_sample: kind.to_s, sample_stored: true, status: :completed)
    end

    def stored?(job)
      job.present? && job.sample_stored? && job.input_sample.present? && job.completed?
    end

    def replay?(job) = job&.replay_of_id.present?

    # The stored run a submission of `kind` with `attrs` (the job's attributes as
    # the controller creates it) opens, or nil when it must run.
    def replayable(kind, job_type:, attrs:)
      stored = stored_run(kind)
      return nil unless stored&.results_ready? && stored.job_type == job_type.to_s

      candidate = Job.new(job_type: job_type, **attrs)
      same = SETTINGS.fetch(kind).all? do |key|
        candidate.public_send(key).as_json == stored.public_send(key).as_json
      end
      same ? stored : nil
    end

    # Turns a new job into the replay of `stored`. Its row is complete at once
    # (no worker takes it); `view` presents it as running until completed_at.
    def start!(job, stored, now: Time.current)
      job.update!(
        replay_of: stored, input_sample: stored.input_sample, status: :completed, progress: 100,
        current_step: "Opened the stored run of this sample", started_at: now, completed_at: now + SECONDS,
        reference_accession: job.reference_accession.presence || stored.reference_accession,
        reference_details: stored.reference_details, result_accession: stored.result_accession,
        comparison_status: stored.comparison_status, similarity_score: stored.similarity_score
      )
      job
    end

    def replaying?(job, at: Time.current)
      replay?(job) && job.completed_at.present? && job.completed_at > at
    end

    # What the status page and the submissions list show for a replay at `now`:
    # the stages while it lasts, and in every case the stored run it opens.
    def view(job, now: Time.current)
      return {} unless replay?(job)

      stored = job.replay_of
      overlay = { replay: stored && describe(stored) }
      return overlay unless replaying?(job, at: now)

      steps = STEPS.fetch(job.input_sample, STEPS["fasta"])
      fraction = ((now - job.started_at) / SECONDS).clamp(0.0, 0.999)
      overlay.merge(
        status: "running", active: true, progress: (5 + (90 * fraction)).round,
        current_step: steps[(fraction * steps.size).floor], completed_at: nil,
        comparison_status: job.file? ? "running" : job.comparison_status
      )
    end

    # How the stored run is named on the pages that show it. Its minutes are the
    # run's own, without the time it waited in the queue.
    def describe(stored)
      entry = SampleInputs.new.entries.find { |e| e.kind == stored.input_sample }
      started = stored.started_at || stored.created_at
      {
        stored_job_id: stored.job_id,
        title: entry&.settings&.fetch("title", nil),
        computed_on: stored.completed_at&.to_date&.iso8601,
        minutes: stored.completed_at && started && ((stored.completed_at - started) / 60.0).round(1)
      }
    end

    # The address a replay's results open: its stored run's, or that sample's
    # current stored run when the one it opened has been replaced.
    def results_target(job)
      stored = job.replay_of
      stored = stored_run(job.input_sample) unless stored?(stored)
      stored
    end

    # Marks a finished real run of an unchanged sample as that sample's stored
    # run. The previous stored run returns to the normal retention, and the
    # replays that opened it open the new one.
    def store!(job)
      raise NotStorable, "#{job.job_id} is not a submission of a sample file" if job.input_sample.blank?
      raise NotStorable, "#{job.job_id} replayed a stored run; store a real run" if replay?(job)
      raise NotStorable, "#{job.job_id} has not finished (#{job.status})" unless job.results_ready?
      unless JOB_TYPES[job.input_sample] == job.job_type
        raise NotStorable, "#{job.job_id} is a #{job.job_type} job, not a #{job.input_sample} run"
      end

      Job.transaction do
        previous = Job.where(input_sample: job.input_sample, sample_stored: true).where.not(id: job.id).to_a
        Job.where(id: previous.map(&:id)).update_all(sample_stored: false, updated_at: Time.current)
        Job.where(replay_of_id: previous.map(&:id)).update_all(replay_of_id: job.id, updated_at: Time.current)
        job.update!(sample_stored: true)
        previous
      end
    end

    # The forms' sample list, with whether an unchanged submission opens a stored run.
    def for_browser(kinds)
      SampleInputs.for_browser(kinds).to_h do |kind, sample|
        [ kind, sample.merge("stored_run" => stored_run(kind).present?) ]
      end
    end
  end
end
