# Server middleware: a job that fails while this Sidekiq process is stopping
# goes back to its queue as it was, instead of spending a retry.
#
# When Sidekiq stops it waits up to its timeout (25 s) for running jobs, then
# pushes the ones still running back to Redis with their payload unchanged and
# raises Sidekiq::Shutdown in their threads. A job whose tools die first fails
# instead: systemd's default KillMode=control-group sends SIGTERM to every
# process in the unit at once, so bcftools exits with signal 15 and the job
# raises an ordinary error. That error spent the job's one retry, and a second
# restart during the same job failed it for good (26 November 2026,
# "decompression of normalized.vcf.gz was interrupted (signal 15)").
#
# So an error raised after the stop began is held: this thread waits until
# Sidekiq's stop timeout runs out, Sidekiq requeues the job like any other
# that was still running, and the Sidekiq::Shutdown it raises here ends the
# wait. A real fault fails again on the next run and is retried as usual.
#
# systemd signals the tools and Sidekiq at the same moment, and Sidekiq fires
# :shutdown only once its main thread has handled the signal, so a tool can
# die a few milliseconds before the flag is set. An error is therefore held
# for up to GRACE seconds to see whether a stop is beginning before it is
# raised; a genuine failure reaches the retry set that much later.
#
# Loaded by config/initializers/sidekiq.rb before the app's classes can be
# autoloaded, so it lives outside the autoloaded part of lib/
# (config/application.rb).
class SidekiqRequeueOnShutdown
  include Sidekiq::ServerMiddleware

  class << self
    # Set by the :shutdown lifecycle event, which Sidekiq fires as it begins to stop.
    def shutdown_began! = (@shutting_down = true)
    def shutting_down? = !!@shutting_down
    def reset! = (@shutting_down = false)
  end

  GRACE = 2.0

  def initialize(poll: 0.25, grace: GRACE)
    @poll = poll
    @grace = grace
  end

  def call(_job_instance, job, _queue)
    yield
  rescue Sidekiq::Shutdown
    raise
  rescue StandardError => e
    raise unless stopping?

    logger.warn("#{job['class']} #{job['jid']} #{Array(job['args']).first}: #{e.class} while Sidekiq was stopping " \
                "(#{e.message.to_s.truncate(200)}); leaving the job for Sidekiq to put back on its queue")
    # Sidekiq::Shutdown ends this, raised by Sidekiq once the job is back in Redis.
    loop { sleep @poll }
  end

  private

  # Whether this process is stopping, or begins to within the grace period.
  def stopping?
    deadline = Process.clock_gettime(Process::CLOCK_MONOTONIC) + @grace
    until self.class.shutting_down?
      return false if Process.clock_gettime(Process::CLOCK_MONOTONIC) >= deadline

      sleep @poll
    end
    true
  end
end
