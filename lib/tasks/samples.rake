namespace :samples do
  desc "Check the sample inputs offered beside the submission forms (config/sample_inputs.yml): present, right size, right sha256"
  task verify: :environment do
    results = SampleInputs.new.verify
    abort "No samples are configured in #{SampleInputs::CONFIG}." if results.empty?

    results.each do |result|
      puts format("%-14s %-45s %s", result[:kind], result[:file], result[:ok] ? "ok" : result[:problem])
    end
    failed = results.count { |result| !result[:ok] }
    abort "#{failed} of #{results.size} samples are not ready; their forms hide the sample button." if failed.positive?
    puts "All #{results.size} samples are ready."
  end

  desc "Mark a finished real run of an unchanged sample as its stored run, which unchanged sample submissions open (SampleReplay): JOB_ID=job_…"
  task store: :environment do
    job_id = ENV["JOB_ID"].presence or abort "Give JOB_ID=job_… (a finished run of an unchanged sample file)."
    job = Job.find_by(job_id: job_id) or abort "No job #{job_id}."
    previous = SampleReplay.store!(job)
    about = SampleReplay.describe(job)
    puts "#{job.job_id} is the stored run of #{job.input_sample} (#{about[:title]}), computed #{about[:computed_on]} " \
         "in #{about[:minutes]} min."
    previous.each { |old| puts "#{old.job_id} is no longer stored; it now follows the normal retention." }
  rescue SampleReplay::NotStorable => e
    abort e.message
  end

  desc "List the stored run of each sample input, and how many submissions have opened it"
  task stored: :environment do
    SampleInputs::KINDS.each do |kind|
      job = SampleReplay.stored_run(kind)
      next puts(format("%-14s none: unchanged submissions of this sample run in full", kind)) unless job

      replays = Job.where(replay_of_id: job.id).count
      puts format("%-14s %s  computed %s in %s min  opened by %d submission(s)", kind, job.job_id,
                  job.completed_at.to_date, SampleReplay.describe(job)[:minutes], replays)
    end
  end
end
