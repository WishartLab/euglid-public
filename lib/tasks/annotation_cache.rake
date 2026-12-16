# The per-allele annotation cache: what it holds, and what nothing can use (F14).
#
#   bundle exec rake annotation_cache:status
#   bundle exec rake annotation_cache:prune          # reports, deletes nothing
#   bundle exec rake annotation_cache:prune FORCE=1  # deletes
#
# **What the cache costs, stated plainly**, because "it doubles the storage" is
# only true of a pipeline that has run once.
#
# Catalog-derived annotations are written twice: once into the run's own row,
# which is what `FilterSetEvaluator` joins, and once into a shared row keyed by
# catalog snapshot, which is what the next run reads instead of re-deriving. For
# N runs over a shared allele the storage is N + 1 rather than N, so the cache is
# a 1/N overhead that shrinks as the cohort grows — and it buys skipping an
# ANNOVAR invocation and a tabix seek per source for the ~93% of alleles that are
# common variants.
#
# The N is the real cost and the cache did not cause it. Collapsing it needs the
# catalog fields to live *only* in the shared row, and that is not a change to the
# filter join alone: every local stage — ACMG evidence, ClinGen CNV scoring,
# protein features, ClinVar protein matching, phenotype match — reads the run's
# row expecting the catalog fields to be in it. Six read paths, not one.
#
# **What is unbounded is the other axis.** A catalog rebuild changes the
# fingerprint, and the rows at the old one are dead the moment no run references
# them. Nothing removed them. Over a year of gnomAD, dbNSFP and VEP releases that
# is one full copy of the annotation set per rebuild, kept forever, which is a
# real cost with no upside at all. That is what these tasks are for.
namespace :annotation_cache do
  desc "What the per-allele annotation cache holds, by catalog snapshot"
  task status: :environment do
    entries = AnnotationCache.inventory
    if entries.empty?
      puts "  the cache is empty — no run has annotated anything yet"
      next
    end

    puts format("  %-38s %12s  %-10s %s", "SNAPSHOT", "ROWS", "REFERENCED", "LAST WRITTEN")
    entries.each do |e|
      puts format("  %-38s %12s  %-10s %s",
                  e["snapshot"] || "(none)", e["rows"].to_fs(:delimited),
                  e["referenced"] ? "yes" : "no", e["last_written"])
    end

    dead = entries.reject { |e| e["referenced"] }.sum { |e| e["rows"] }
    puts
    puts format("  %s rows across %d snapshot(s); %s at a snapshot no run references",
                entries.sum { |e| e["rows"] }.to_fs(:delimited), entries.size,
                dead.to_fs(:delimited))
    puts "  `rake annotation_cache:prune` to see what would go." if dead.positive?
  end

  desc "Remove cache rows at snapshots no run references (FORCE=1 to delete)"
  task prune: :environment do
    force = ENV["FORCE"].present?
    grace = (ENV["GRACE_DAYS"].presence || 2).to_i.days

    result = AnnotationCache.prune!(grace: grace, dry_run: !force)

    puts "  live snapshots: #{result['live_snapshots'].join(', ').presence || '(none)'}"
    result["prunable"].each { |snapshot, rows| puts format("    %-38s %s", snapshot, rows.to_fs(:delimited)) }

    if result["rows"].zero?
      puts "  nothing to prune"
    elsif force
      puts "  deleted #{result['deleted'].to_fs(:delimited)} rows"
    else
      puts "  #{result['rows'].to_fs(:delimited)} rows would be deleted; FORCE=1 to do it"
      puts "  (rows written in the last #{grace.inspect} are kept whatever their snapshot —"
      puts "   a run does not record its snapshot until its receipt is written, so a"
      puts "   pruning during an annotation would otherwise delete rows it is still using)"
    end
  end
  # Runs annotated before reference mode copied every cached annotation onto
  # themselves, about 8 GB for a whole-genome trio. This reads them from the
  # cache instead and deletes the copies, leaving what a reader sees unchanged
  # (RunAnnotationCompactor). Dry run unless FORCE=1.
  desc "Convert a run's copied annotations to read from the cache (RUN=id [SNAPSHOT=] [FORCE=1])"
  task compact_run: :environment do
    run = AnalysisRun.find(ENV.fetch("RUN"))
    compactor = RunAnnotationCompactor.new(run, snapshot: ENV["SNAPSHOT"])
    survey = compactor.survey
    puts "  run #{run.id} against #{compactor.snapshot}"
    puts format("  %s rows: %s identical to the cache, %s with keys of their own, %s with no cache row, " \
                "%s lacking a key the cache has; %s candidates kept whole",
                *[ survey.rows, survey.identical, survey.extra_keys, survey.no_base, survey.base_has_more,
                   survey.candidates ].map { |n| n.to_fs(:delimited) })
    unless ENV["FORCE"].present?
      puts "  dry run; FORCE=1 to convert"
      next
    end

    result = compactor.compact!
    puts "  deleted #{result['deleted'].to_fs(:delimited)} rows, kept only differing keys on " \
         "#{result['stripped'].to_fs(:delimited)}; run #{run.id} now reads base #{compactor.snapshot}"
  rescue RunAnnotationCompactor::Error => e
    abort "  #{e.message}"
  end
end
