# FASTA submission results.
namespace :submissions do
  # ---------------------------------------------------------------------------
  # submissions:build_maps
  #
  # The results page opens on the upload's own map, `submission.cgview.json`,
  # which every comparison writes since report format v4. A result completed
  # before then has none, so its page opens on the comparison. This pass asks
  # the bioservice (`POST /process/submission-map`, on the pipeline host) to
  # build each missing map from the artifacts the result kept: its sequences,
  # transferred genes, alignment, unaligned stretches and differences. The
  # upload FASTA was reclaimed when the comparison completed, so these maps
  # have no GC plot, and say so. A map the comparison pipeline wrote is never
  # replaced, and an existing backfilled map only with FORCE=1, so the pass is
  # safe to rerun. With FORCE=1 an existing map too large for a browser to draw
  # (written before maps were fitted, such as a 4 Gbp draft assembly's) is
  # fitted in place, keeping its GC plot.
  # ---------------------------------------------------------------------------
  desc "Build the submission map of completed FASTA results saved without one: [JOB=job_...[,job_...]] [FORCE=1] [DRY_RUN=1]"
  task build_maps: :environment do
    jobs = Job.where(job_type: "file", comparison_status: "completed").order(:id)
    jobs = jobs.where(job_id: ENV["JOB"].split(",").map(&:strip)) if ENV["JOB"].present?
    force = ENV["FORCE"] == "1"
    dry_run = ENV["DRY_RUN"] == "1"
    counts = Hash.new(0)

    jobs.find_each do |job|
      dir = JobArtifacts.upload_dir(job)
      unless dir && File.directory?(dir)
        puts "#{job.job_id}: no upload directory"
        counts[:missing] += 1
        next
      end
      if File.size?(File.join(dir, "submission.cgview.json")) && !force
        counts[:present] += 1
        next
      end
      if dry_run
        puts "#{job.job_id}: would build from #{dir}"
        counts[:would_build] += 1
        next
      end

      begin
        result = BioServiceClient.post(
          "/process/submission-map",
          { job_id: job.job_id, upload_dir: BioServiceClient.portable_path(dir), force: force },
          url: BioServiceClient.pipeline_url
        )
        if !result["success"]
          puts "#{job.job_id}: failed: #{result['error']}"
          counts[:failed] += 1
        elsif result["fitted"]
          puts "#{job.job_id}: fitted (#{result['features']} features drawn)"
          counts[:fitted] += 1
        elsif result["built"]
          puts "#{job.job_id}: built (#{result['sequences']} sequences, #{result['features']} features, " \
               "GC #{result['gc_recorded'] ? 'recorded' : 'not recorded'})"
          counts[:built] += 1
        else
          puts "#{job.job_id}: skipped (#{result['skipped']})"
          counts[:skipped] += 1
        end
      rescue BioServiceClient::Error => e
        puts "#{job.job_id}: failed: #{e.message}"
        counts[:failed] += 1
      end
    end

    puts "Built #{counts[:built]}, fitted #{counts[:fitted]}, already present #{counts[:present]}, skipped #{counts[:skipped]}, " \
         "no directory #{counts[:missing]}, failed #{counts[:failed]}" \
         "#{dry_run ? ", would build #{counts[:would_build]}" : ''}"
  end

  # ---------------------------------------------------------------------------
  # submissions:deploy_check
  #
  # Whether a deploy now would interrupt running work (DeployReadiness). The
  # deploy guard runs it in the live release before the deploy changes
  # anything (lib/capistrano/tasks/safe_deploy.rake). With WAIT_MINUTES it
  # checks again every minute until nothing is running or the time is up.
  # The last line is "DEPLOY_CHECK clear" or "DEPLOY_CHECK blocked", and the
  # exit status 0 or 3, for the guard to read.
  # ---------------------------------------------------------------------------
  desc "Whether a deploy now would interrupt running work: [WAIT_MINUTES=n]"
  task deploy_check: :environment do
    $stdout.sync = true
    deadline = Time.current + ENV.fetch("WAIT_MINUTES", "0").to_i.minutes
    loop do
      readiness = DeployReadiness.new
      puts readiness.report
      if readiness.clear?
        puts "DEPLOY_CHECK clear"
        exit 0
      end
      break if Time.current >= deadline

      puts "Checking again in a minute (waiting until #{deadline.utc.strftime('%H:%M')} UTC)."
      sleep 60
    end
    puts "DEPLOY_CHECK blocked"
    exit 3
  end
end
