# Helixer de novo prediction as Hugging Face Jobs (docs/FASTA_PIPELINE.md,
# "Helixer gene prediction"; docs/RAKE_TASKS.md, "helixer:check").
namespace :helixer do
  desc "Show what the Helixer service at HELIXER_SERVICE_URL would run: Hugging Face account, bucket, GPU types, models"
  task check: :environment do
    url = BioServiceClient.helixer_url
    abort "HELIXER_SERVICE_URL is not set: every FASTA submission that needs Helixer records it as unavailable." unless url

    health = BioServiceClient.helixer_health
    wrapper = health["wrapper"] || {}
    puts "Service:      #{url}"
    puts "Account:      #{health['account'] || 'not reached'} (namespace #{health['namespace'] || 'not set'})"
    puts "Bucket:       #{health['bucket'] || 'not set'}"
    puts "Image:        #{health['image']}"
    puts "Lab script:   #{wrapper['path']} (#{wrapper['present'] ? 'present' : 'MISSING'}; pinned sha256 #{wrapper['sha256']})"
    flavors = Array(health["flavors"]).map do |flavor|
      price = flavor["usd_per_hour"] ? format("$%.2f/h", flavor["usd_per_hour"]) : "unknown price"
      "#{flavor['name']} (#{[ flavor['gpu'], flavor['vcpu'] && "#{flavor['vcpu']} vCPU", price ].compact.join(', ')})"
    end
    puts "GPU types:    #{flavors.join(' -> ').presence || 'none'}; next type after #{health['wait_minutes']} min waiting"
    puts "Limits:       #{health['gpu_slots']} Jobs at once, #{health['timeout']} each; worker #{health['worker']}; " \
         "queue #{health.dig('queue', 'queued')} queued, #{health.dig('queue', 'running')} running"
    (health["models"] || {}).each do |lineage, model|
      state = model["available"] ? "ready" : "unavailable: #{model['reason']}"
      puts format("  %-13s %s (%s)", lineage, model["path"], state)
    end
    problems = Array(health["problems"])
    abort "Not ready: #{problems.join('; ')}." if problems.any? || !health["configured"]
    puts "Ready."
  rescue BioServiceClient::Error => e
    abort "The Helixer service did not answer: #{e.message}"
  end
end
