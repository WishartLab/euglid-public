require Rails.root.join("lib/sidekiq_requeue_on_shutdown").to_s

Sidekiq.configure_server do |config|
  config.redis = { url: ENV.fetch("REDIS_URL", "redis://localhost:6379/0") }

  # A job that fails once this process has begun to stop is put back on its
  # queue by Sidekiq instead of spending a retry (lib/sidekiq_requeue_on_shutdown.rb).
  config.server_middleware { |chain| chain.add SidekiqRequeueOnShutdown }
  config.on(:shutdown) { SidekiqRequeueOnShutdown.shutdown_began! }

  # A submission whose worker has no attempt left is failed here, and only here:
  # until then it stays running on its step (see SubmissionWorker). Resolved when
  # a job dies rather than now, because app classes cannot be autoloaded while
  # the app is still initializing.
  config.death_handlers << ->(job_hash, error) { SubmissionFailure.finalize!(job_hash, error) }
  # A Helixer worker out of retries ends its prediction; the job stands.
  config.death_handlers << ->(job_hash, error) { HelixerPrediction.worker_died!(job_hash, error) }

  # Admin/rake-triggered reference builds (genomes:ref_annotations ASYNC=1 and
  # friends) run on their own capsule so they don't claim the interactive
  # thread pool. Four run at once by default: each is one request to the
  # pipeline host, which serializes the MMseqs2 step itself
  # (MMSEQS_MAX_CONCURRENT), so the others overlap their downloads and FASTA
  # writing with it. SIDEKIQ_BULK_CONCURRENCY overrides. A user's reference
  # build from the web form goes to genome_processing on the default capsule.
  config.capsule("bulk") do |cap|
    cap.concurrency = [ ENV.fetch("SIDEKIQ_BULK_CONCURRENCY", 4).to_i, 1 ].max
    cap.queues = %w[genome_processing_bulk]
  end

  # Native WGS annotation opens large tabix catalogs and runs consequence tools.
  # Keep it out of the interactive pool and serialize it by default so several
  # simultaneous uploads cannot saturate the annotation volume or memory.
  config.capsule("variant_annotation") do |cap|
    cap.concurrency = ENV.fetch("SIDEKIQ_VARIANT_CONCURRENCY", 1).to_i.clamp(1, 4)
    cap.queues = %w[vcf_processing]
  end

  # A FASTA comparison runs minimap2, the miniprot protein track and compleasm on
  # the pipeline host, whose comparison worker runs one at a time; a mammalian
  # one may need about 70 GB there, estimated from miniprot's measured 28.2 GB on
  # human (two such indexes on a reference's first comparison, plus minimap2).
  # This capsule only queues them there and checks on them
  # (ReferenceComparisonJob, ReferenceComparisonPollJob).
  config.capsule("fasta_comparison") do |cap|
    cap.concurrency = ENV.fetch("SIDEKIQ_COMPARISON_CONCURRENCY", 1).to_i.clamp(1, 4)
    cap.queues = %w[fasta_comparison]
  end

  # Helixer de novo predictions run as Hugging Face Jobs, which the Helixer
  # service queues and follows (bioservice/services/helixer_queue.py). This
  # capsule only queues them there, checks on them and, when one finishes,
  # waits for the pipeline host to add its predictions to the results, a few
  # minutes for a mammal (HelixerPredictionJob, HelixerPollJob,
  # HelixerCancelJob). Two threads, so one such wait does not hold up the checks.
  config.capsule("helixer") do |cap|
    cap.concurrency = ENV.fetch("SIDEKIQ_HELIXER_CONCURRENCY", 2).to_i.clamp(1, 4)
    cap.queues = %w[helixer]
  end

  # One connection per thread across every capsule (plus the heartbeat), not
  # database.yml's RAILS_MAX_THREADS, which is sized for Puma.
  config.on(:startup) do
    pool = DatabasePool.ensure_at_least!(config.total_concurrency + 2)
    Sidekiq.logger.info("database pool: #{pool} connections for #{config.total_concurrency} threads")
  end

  # Recurring maintenance. load_from_hash! with source "schedule" replaces the
  # whole schedule: an entry removed here stops running at the next start.
  # It removes only entries it loaded as "schedule", though, and until
  # 2026-12-14 they were loaded without a source ("dynamic"), so
  # expire_precheck_jobs, removed here on 2026-11-18, stayed scheduled and
  # failed every hour. `retired` names the entries loaded that way and since
  # removed; each start destroys them.
  config.on(:startup) do
    retired = %w[expire_precheck_jobs]
    retired.each { |name| Sidekiq::Cron::Job.destroy(name) }

    schedule = {
      # Submissions parked on the retired confirmation gate; see the job.
      "select_parked_references" => {
        "cron"  => "*/10 * * * *",
        "class" => "SelectParkedReferencesJob",
        "queue" => "low"
      },
      "cleanup_old_jobs" => {
        "cron"  => ENV.fetch("JOB_CLEANUP_CRON", "23 4 * * *"), # nightly
        "class" => "CleanupOldJobsJob",
        "queue" => "low"
      },
      # Contact-page messages past the retention the privacy page states.
      "cleanup_feedback" => {
        "cron"  => "41 4 * * *",
        "class" => "FeedbackCleanupJob",
        "queue" => "low"
      }
    }

    errors = Sidekiq::Cron::Job.load_from_hash!(schedule, source: "schedule")
    Sidekiq.logger.error("sidekiq-cron schedule rejected: #{errors}") if errors.present?
  end
end

Sidekiq.configure_client do |config|
  config.redis = { url: ENV.fetch("REDIS_URL", "redis://localhost:6379/0") }
end
