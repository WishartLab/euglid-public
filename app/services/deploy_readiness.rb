# What a deploy would interrupt right now. The deploy guard asks before it
# changes anything (`rake submissions:deploy_check`, run by
# lib/capistrano/tasks/safe_deploy.rake; docs/DEPLOYMENT.md, "Deploying
# without interrupting submissions").
#
# A deploy restarts Sidekiq. Sidekiq pushes the jobs it is running back to
# Redis, and the next process starts each one again from its first step, so a
# deploy costs a whole-genome trio up to an hour and a quarter of work. Jobs
# still waiting in a queue lose nothing. Neither does a FASTA comparison
# running on the pipeline host: its worker finishes the comparison before it
# restarts, and Rails only checks on it with short jobs. Nor does a Helixer
# prediction: it runs as a Hugging Face Job, which the restarted Helixer
# service follows again. So the work that blocks a deploy is what Sidekiq is
# executing, less the short housekeeping jobs that are rescheduled anyway.
class DeployReadiness
  # Short, and harmless to run again: a deploy never blocks on these. Helixer's
  # last check also adds the predictions to the results, minutes for a mammal;
  # cut short, a later check adds them again (HelixerPollJob::MERGE_GUARD).
  HOUSEKEEPING = [
    *%w[SelectParkedReferencesJob CleanupOldJobsJob ReferenceComparisonPollJob ReferenceComparisonCancelJob
        SubmissionDeletionJob],
    *HelixerPrediction::WORKERS
  ].freeze
  # Reference builds an administrator started from a rake task.
  BULK_QUEUES = %w[genome_processing_bulk].freeze

  Work = Struct.new(:worker, :queue, :args, :started_at, :job, keyword_init: true) do
    def submission? = job.present?
    def bulk? = BULK_QUEUES.include?(queue)
  end

  attr_reader :checked_at

  # `work` is Sidekiq's [process, thread, work] triples (Sidekiq::WorkSet);
  # injectable so the decision can be tested without a running Sidekiq.
  def initialize(work: Sidekiq::WorkSet.new, now: Time.current)
    @checked_at = now
    @busy = work.map { |_process, _thread, item| to_work(item) }
  end

  # Running work a deploy would restart from its first step.
  def interrupted
    @interrupted ||= @busy.reject { |item| HOUSEKEEPING.include?(item.worker) }
  end

  def clear? = interrupted.empty?

  # Submissions running on the pipeline host's comparison worker rather than
  # in Sidekiq. A deploy does not interrupt them.
  def on_pipeline_host
    @on_pipeline_host ||= Job.where(job_type: :file, comparison_status: "running")
                             .where.not(job_id: interrupted.filter_map { |item| item.job&.job_id })
                             .order(:created_at).to_a
  end

  # Submissions waiting for a worker. They start once the deploy is done.
  def waiting
    @waiting ||= Job.where(status: %i[pending queued]).order(:created_at).to_a
  end

  def report
    lines = [ "Deploy check at #{checked_at.utc.strftime('%Y-%m-%d %H:%M:%S')} UTC" ]
    if clear?
      lines << "Nothing is running that a deploy would interrupt."
    else
      lines << "Running now: a deploy would push each of these back to its queue, and it would start again from its first step."
      interrupted.each { |item| lines << "  #{describe(item)}" }
    end
    if on_pipeline_host.any?
      lines << "Comparisons running on the pipeline host (a deploy lets them finish): " \
               "#{on_pipeline_host.map(&:job_id).join(', ')}"
    end
    lines << "Submissions waiting in a queue (they start after the deploy): #{waiting.size}" if waiting.any?
    lines
  end

  private

  def to_work(item)
    record = item.job
    args = Array(record.args)
    worker = record.display_class.to_s
    Work.new(worker: worker, queue: item.queue, args: args, started_at: item.run_at,
             job: submission_worker?(worker) ? Job.find_by(job_id: args.first.to_s) : nil)
  end

  def submission_worker?(name)
    klass = name.safe_constantize
    klass.is_a?(Class) && klass.include?(SubmissionWorker)
  end

  def describe(item)
    minutes = ((checked_at - item.started_at) / 60).floor
    since = "for #{minutes} min"
    if item.submission?
      job = item.job
      step = [ job.current_step.presence, (job.progress ? "#{job.progress}%" : nil) ].compact.join(", ")
      "#{job.job_id} (#{job.job_type}, #{item.worker}) #{since}: #{step.presence || job.status}"
    elsif item.bulk?
      "#{item.worker} #{item.args.first(2).map(&:to_s).join(' ')} #{since} (an administrator's bulk build)".squish
    else
      "#{item.worker} #{since} (queue #{item.queue})"
    end
  end
end
