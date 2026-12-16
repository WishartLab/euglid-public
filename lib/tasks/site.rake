namespace :site do
  desc "Request the home page, the forms, both examples and their API calls once, so the first visitor after a deploy is not the slow one (WARM_BASE_URL overrides https://APP_HOST); always exits 0"
  task warm: :environment do
    warmer = CacheWarmer.new
    puts "Warming #{CacheWarmer.base_url}"
    results = warmer.run
    results.each do |result|
      outcome = result.error || result.status
      puts format("  %-8s %6.2f s  %s", result.ok? ? "ok" : "WARN", result.seconds, "#{result.path} (#{outcome})")
    end
    failed = results.reject(&:ok?)
    total = results.sum(&:seconds).round(1)
    puts(failed.empty? ? "Warmed #{results.size} paths in #{total} s." :
           "Warmed #{results.size - failed.size} of #{results.size} paths in #{total} s; check the WARN lines (the deploy is unaffected).")
  rescue StandardError => e
    # Never fail the caller: a cold cache costs one slow page, not a deploy.
    puts "Cache warm-up skipped: #{e.class}: #{e.message}"
  end
end
