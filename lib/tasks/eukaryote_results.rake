namespace :variants do
  namespace :eukaryote do
    desc "Give every other-eukaryote result still published as JSON pages its Parquet tables, " \
         "on the pipeline host (ONLY=job_id,list; PARALLEL=4 at a time)"
    task upgrade_results: :environment do
      jobs = EukaryoteResultTasks.results(only: ENV["ONLY"]).reject { |_job, artifacts| artifacts.upgraded? }
      puts "#{jobs.size} result(s) to upgrade"
      EukaryoteResultTasks.each_in_parallel(jobs.map(&:first)) do |job|
        started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
        EukaryoteResultUpgradeJob.new.perform(job.job_id)
        puts format("%s: upgraded in %.0f s", job.job_id, Process.clock_gettime(Process::CLOCK_MONOTONIC) - started)
      end
    end

    desc "List, or with CONFIRM=1 delete, what upgraded other-eukaryote results no longer read: " \
         "JSON pages/ and details/, saved selections built as copies (selection_<id>/) and unfinished " \
         "selection or upgrade work directories (ONLY=job_id,list)"
    task prune_json: :environment do
      confirm = ENV["CONFIRM"] == "1"
      freed = 0
      EukaryoteResultTasks.results(only: ENV["ONLY"]).each do |job, artifacts|
        unless artifacts.upgraded?
          puts "#{job.job_id}: not upgraded yet, kept (rake variants:eukaryote:upgrade_results)"
          next
        end
        base = File.dirname(job.variant_manifest_path)
        stale = EukaryoteResultTasks.stale_paths(base)
        next if stale.empty?

        bytes = stale.sum { |path| EukaryoteResultTasks.disk_usage(path) }
        freed += bytes
        stale.each { |path| puts "#{job.job_id}: #{confirm ? 'deleting' : 'would delete'} #{path.delete_prefix("#{base}/")}" }
        puts "#{job.job_id}: #{ActiveSupport::NumberHelper.number_to_human_size(bytes)}"
        stale.each { |path| FileUtils.rm_rf(path) } if confirm
      end
      puts "#{confirm ? 'Freed' : 'Would free'} #{ActiveSupport::NumberHelper.number_to_human_size(freed)}" \
           "#{' (CONFIRM=1 deletes)' unless confirm}"
    end
  end
end

module EukaryoteResultTasks
  module_function

  # Completed other-eukaryote jobs with a published result, and the result as Rails reads it.
  def results(only: nil)
    ids = only.to_s.split(/[\s,]+/).reject(&:blank?)
    scope = Job.where(job_type: :eukaryote_vcf, status: :completed).where.not(variant_manifest_path: nil)
    scope = scope.where(job_id: ids) if ids.any?
    scope.order(:id).filter_map do |job|
      artifacts = EukaryoteVariantArtifacts.new(job)
      artifacts.manifest
      [ job, artifacts ]
    rescue EukaryoteVariantArtifacts::Unavailable => e
      warn "#{job.job_id}: #{e.message}"
      nil
    end
  end

  # Inside one result directory: the JSON pages and details, old copied selections,
  # and hidden work directories an interrupted selection or upgrade left behind.
  def stale_paths(base)
    names = %w[pages details .map_genes_retired]
    paths = names.map { |name| File.join(base, name) }.select { |path| File.exist?(path) }
    paths + Dir.glob(File.join(base, "selection_*")) + Dir.glob(File.join(base, ".selection_*")) +
      Dir.glob(File.join(base, ".tables_*"))
  end

  def disk_usage(path)
    return File.size(path) if File.file?(path)

    Dir.glob(File.join(path, "**", "*"), File::FNM_DOTMATCH).sum { |child| File.file?(child) ? File.size(child) : 0 }
  end

  def each_in_parallel(items)
    workers = Integer(ENV.fetch("PARALLEL", "4")).clamp(1, 8)
    DatabasePool.ensure_at_least!(workers * 2 + 1)
    queue = Queue.new
    items.each { |item| queue << item }
    queue.close
    failures = Queue.new
    Array.new(workers) do
      Thread.new do
        while (item = queue.pop)
          Rails.application.executor.wrap do
            yield item
          rescue => e
            warn "#{item.respond_to?(:job_id) ? item.job_id : item}: #{e.message}"
            failures << item
          end
        end
      end
    end.each(&:join)
    abort "#{failures.size} failed" unless failures.empty?
  end
end
