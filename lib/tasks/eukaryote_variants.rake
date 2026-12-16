namespace :variants do
  namespace :references do
    desc "Download and prepare NCBI variant references (ASSEMBLY= or ASSEMBLIES=comma,list; EVA=1 to attach EVA's catalogue; " \
         "REBUILD=1 for a new bundle; INLINE=1 to wait, PARALLEL=4 at a time)"
    task add: :environment do
      accessions = [ ENV["ASSEMBLY"], ENV["ASSEMBLIES"] ].compact.join(",").split(/[\s,]+/).reject(&:blank?).uniq
      abort "Provide ASSEMBLY=GCF_000146045.2 or ASSEMBLIES=accession,accession" if accessions.empty?

      known = ENV["EVA"] == "1" ? "eva" : nil
      EukaryoteReferenceTasks.add!(accessions.map { |accession| [ accession, known ] })
    end

    desc "Build the curated bundles in config/variant_reference_bundles.yml (ONLY=accession,list; REBUILD=1; " \
         "INLINE=1 to wait, PARALLEL=4 at a time)"
    task add_curated: :environment do
      entries = YAML.safe_load_file(Rails.root.join("config/variant_reference_bundles.yml")).fetch("bundles")
      only = ENV["ONLY"].to_s.split(/[\s,]+/).reject(&:blank?)
      entries = entries.select { |entry| only.include?(entry.fetch("accession")) } if only.any?
      abort "No curated bundle matches ONLY=#{ENV['ONLY']}" if entries.empty?

      EukaryoteReferenceTasks.add!(entries.map { |entry| [ entry.fetch("accession"), entry["eva"] ? "eva" : nil ] })
    end

    desc "Build a bundle for every complete non-human genome without one (EVA=0 skips EVA; RETRY_FAILED=1; " \
         "ONLY=accession,list; MIN_GBP= MAX_GBP=; LIMIT=; DRY_RUN=1 lists them; INLINE=1 to wait, PARALLEL=4 at a time)"
    task add_all: :environment do
      gigabases = ->(name) { ENV[name].presence && (BigDecimal(ENV[name]) * 1_000_000_000).to_i }
      candidates = VariantReferenceBackfill.candidates(
        eva: ENV["EVA"] != "0", retry_failed: ENV["RETRY_FAILED"] == "1",
        only: ENV["ONLY"].to_s.split(/[\s,]+/).reject(&:blank?),
        min_bp: gigabases.call("MIN_GBP"), max_bp: gigabases.call("MAX_GBP"))
      candidates = candidates.first(Integer(ENV["LIMIT"], 10)) if ENV["LIMIT"].present?
      total = candidates.sum { |candidate| candidate.sequence_length.to_i }
      puts "#{candidates.size} genome(s) without a variant bundle, #{format('%.2f', total / 1e9)} Gbp of sequence"
      if ENV["DRY_RUN"] == "1"
        candidates.each do |candidate|
          puts [ candidate.accession, candidate.name, candidate.sequence_length, candidate.known_variants || "-",
                 ("#{candidate.requests} request(s)" if candidate.requests.positive?) ].compact.join("\t")
        end
        next
      end
      EukaryoteReferenceTasks.add!(candidates.map { |candidate| [ candidate.accession, candidate.known_variants ] })
    end

    desc "Dry run: which tools in config/variant_annotation_tools.yml apply to each complete non-human genome, " \
         "and why the rest do not (read-only; ONLY=accession,list; GROUP=vertebrates|...|unplaced; OUT=plan.tsv)"
    task tool_plan: :environment do
      group = ENV["GROUP"].presence
      groups = TaxonGroups::GROUPS.keys + [ "unplaced" ]
      abort "GROUP must be one of #{groups.join(', ')}" if group && !groups.include?(group)

      plan = VariantToolPlan.new(only: ENV["ONLY"].to_s.split(/[\s,]+/).reject(&:blank?), group: group)
      puts plan.summary
      if (path = ENV["OUT"].presence)
        File.open(path, "w") { |io| plan.write_tsv(io) }
        puts "", "Wrote one row per genome to #{path}"
      end
    end

    # Requests were taken on genome pages until 2026-11-26, when add_all replaced
    # them; the counts stay readable, and add_all builds the asked-for genomes first.
    desc "List the variant bundle requests visitors made, most requested first"
    task requests: :environment do
      VariantReferenceRequest.includes(:genome).order(status: :asc, request_count: :desc).find_each do |request|
        puts [ request.genome.accession_number, request.genome.genome_name, request.status,
               "#{request.request_count} request(s)", request.last_requested_at&.utc&.iso8601,
               request.decision_note ].compact.join("\t")
      end
    end

    desc "Prepare an immutable eukaryote SnpEff bundle (ASSEMBLY= GFF_RELEASE= SPEC= JSON descriptor; INLINE=1 to wait)"
    task prepare: :environment do
      accession = ENV.fetch("ASSEMBLY")
      release = ENV.fetch("GFF_RELEASE")
      specification = JSON.parse(File.read(ENV.fetch("SPEC")))
      genome = Genome.find_by!(accession_number: accession)
      bundle = VariantReferenceBundle.create!(genome: genome, assembly_accession: accession,
                                              annotation_release: release, preparation: specification)
      if ENV["INLINE"] == "1"
        VariantReferencePrepareJob.new.perform(bundle.id)
        puts "Ready: bundle #{bundle.id}, digest #{bundle.reload.digest}"
      else
        VariantReferencePrepareJob.perform_async(bundle.id)
        puts "Queued reference bundle #{bundle.id}"
      end
    end

    desc "List prepared/preparing variant reference bundles"
    task list: :environment do
      VariantReferenceBundle.order(:id).find_each do |bundle|
        eva = bundle.metadata["known_variants"]
        puts [ bundle.id, bundle.assembly_accession, bundle.annotation_release, bundle.status,
               bundle.error_message, ("EVA #{eva}" if eva) ].compact.join("\t")
      end
    end

    desc "Retire a variant reference from new submissions (BUNDLE=); existing results remain readable"
    task retire: :environment do
      VariantReferenceBundle.find(ENV.fetch("BUNDLE")).update!(status: "retired")
    end
  end
end

# The shared loop behind `add` and `add_curated`. Queued builds run on the bulk
# capsule (SIDEKIQ_BULK_CONCURRENCY); INLINE=1 runs PARALLEL of them here.
module EukaryoteReferenceTasks
  module_function

  def add!(entries)
    rebuild = ENV["REBUILD"] == "1"
    inline = ENV["INLINE"] == "1"
    invalid = entries.map(&:first).reject { |value| value.match?(/\AGC[AF]_\d{9}\.\d+\z/) }
    abort "Use exact versioned assembly accessions: #{invalid.join(', ')}" if invalid.any?

    workers = inline ? Integer(ENV.fetch("PARALLEL", "4")).clamp(1, 16) : 1
    DatabasePool.ensure_at_least!(workers * 2 + 1) if inline
    failures = Queue.new
    queue = Queue.new
    entries.each { |entry| queue << entry }
    queue.close
    Array.new(workers) do
      Thread.new do
        while (entry = queue.pop)
          Rails.application.executor.wrap { add_one(*entry, rebuild: rebuild, inline: inline, failures: failures) }
        end
      end
    end.each(&:join)
    failed = Array.new(failures.size) { failures.pop }
    abort "Could not add: #{failed.join(', ')}" if failed.any?
  end

  def add_one(accession, known_variants, rebuild:, inline:, failures:)
    bundle = nil
    enqueue = false
    enqueued = false
    bundle, enqueue = VariantReferenceImporter.register(accession, rebuild: rebuild, known_variants: known_variants)
    unless enqueue
      puts "#{accession}: keeping bundle #{bundle.id} (#{bundle.status}); use REBUILD=1 for a new bundle"
      return
    end
    if inline
      VariantReferencePrepareJob.new.perform(bundle.id)
      bundle.reload
      eva = bundle.metadata["known_variants"]
      puts "#{accession}: ready, bundle #{bundle.id} (#{bundle.annotation_release})#{"; EVA #{eva}" if eva}"
    else
      jid = VariantReferencePrepareJob.perform_async(bundle.id)
      raise "Reference worker could not be queued" unless jid

      enqueued = true
      puts "#{accession}: queued bundle #{bundle.id}#{' with EVA' if known_variants}; follow variants:references:list"
    end
  rescue => e
    if bundle && enqueue && !enqueued && bundle.digest.blank?
      bundle.update!(status: "failed", error_message: e.message.truncate(1000))
    end
    warn "#{accession}: #{e.message}"
    failures << accession
  end
end
