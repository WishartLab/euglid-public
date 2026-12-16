# A submission's place in the queue it waits in.
#
# Two kinds of submission wait for a worker that takes one at a time: a FASTA
# comparison waits for the pipeline host's comparison worker
# (bioservice/services/comparison_queue.py), and a VCF waits for the
# variant_annotation capsule (config/initializers/sidekiq.rb). While one waits,
# the status page and the submissions list show its place in the queue instead
# of pipeline steps that have not started.
module SubmissionQueue
  module_function

  VARIANT_TYPES = %w[vcf_file annotated_table eukaryote_vcf].freeze

  # How many submissions are ahead of this one, running or queued before it;
  # nil when it is not waiting in a queue.
  def ahead(job)
    if job.running? && job.comparison_status == "running"
      # The host counts them, and ReferenceComparisonPollJob records the count
      # at every check until the comparison starts.
      job.comparison_queue_ahead
    elsif job.queued? && VARIANT_TYPES.include?(job.job_type)
      others = Job.where(job_type: VARIANT_TYPES).where.not(id: job.id)
      others.running.or(others.queued.where(created_at: ...job.created_at)).count
    end
  end

  # What a waiting variant submission waits for, so the status page can show that
  # the queue is moving and roughly how long the wait is: the kind of submission
  # running and when it started, and an estimate from how long recent runs of each
  # kind took (worker start to finish). The estimate is nil when a kind has too few
  # finished runs, or when the one running has already gone past its kind's typical
  # time (a whole genome or a large family): a guess then would only be wrong.
  # No job ids or file names: the other submissions are someone else's.
  KINDS = { "vcf_file" => "human VCF", "annotated_table" => "human VCF", "eukaryote_vcf" => "other-eukaryote VCF" }.freeze
  # annotated_table runs are the human pipeline's; they are timed with its uploads.
  TIMED_AS = { "annotated_table" => "vcf_file" }.freeze
  RECENT_RUNS = 20
  MIN_RUNS = 3

  def variant_wait(job, now: Time.current)
    return unless job.queued? && VARIANT_TYPES.include?(job.job_type)

    others = Job.where(job_type: VARIANT_TYPES).where.not(id: job.id)
    running = others.running.order(:started_at).pluck(:job_type, :started_at)
    queued = others.queued.where(created_at: ...job.created_at).pluck(:job_type)
    typical = Hash.new { |memo, type| memo[type] = typical_seconds(type) }

    longer = false
    left = running.map do |type, started|
      next unless (seconds = typical[type]) && started
      remaining = seconds - (now - started)
      longer = true if remaining <= 0
      remaining.positive? ? [ remaining, 60 ].max : nil
    end
    waits = left + queued.map { |type| typical[type] }

    {
      running: running.map { |type, started| { kind: KINDS.fetch(type), started_at: started&.iso8601 } },
      running_longer_than_usual: longer,
      estimate_seconds: waits.all? ? waits.sum.round : nil,
      run_seconds: typical[job.job_type]
    }
  end

  # The median run of the last RECENT_RUNS finished submissions of this kind, in
  # seconds, or nil with fewer than MIN_RUNS to go on.
  def typical_seconds(job_type)
    type = TIMED_AS.fetch(job_type, job_type)
    spans = Job.completed.where(job_type: type).where.not(started_at: nil).where.not(completed_at: nil)
               .order(completed_at: :desc).limit(RECENT_RUNS)
               .pluck(:started_at, :completed_at).map { |started, completed| completed - started }
               .select(&:positive?).sort
    return if spans.size < MIN_RUNS

    spans[spans.size / 2].round
  end
end
