# Genome-related maintenance and ingestion tasks.
#
# Ported from the legacy Django project's scripts/ and
# genomes/management/commands/ directories.
#
# Pure-Ruby tasks operate directly against ActiveRecord. Tasks that need
# heavy bioinformatics work (NCBI datasets, sourmash) POST to the FastAPI
# bioservice via BioServiceClient and persist results via
# PipelineResultPersister.

require "csv"
require "fileutils"
require "json"

namespace :genomes do
  # ---------------------------------------------------------------------------
  # Pure-Ruby maintenance / maintenance tasks
  # ---------------------------------------------------------------------------

  desc "Compute ACGT nucleotide counts per genome from chromosome sequences"
  task actg_count: :environment do
    scope = Genome.order(:accession_number)
    total = scope.count
    processed = 0
    skipped = 0

    scope.find_each(batch_size: 50) do |genome|
      processed += 1

      if [ genome.adenine_count, genome.cytosine_count,
          genome.thymine_count, genome.guanine_count ].any? { |c| c.present? && c.positive? }
        puts "[#{processed}/#{total}] #{genome.accession_number}: already counted, skipping"
        skipped += 1
        next
      end

      row = Chromosome
        .where(genome_id: genome.id)
        .where.not(sequence: nil)
        .pick(
          Arel.sql("COALESCE(SUM(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^A]', '', 'g'))), 0)"),
          Arel.sql("COALESCE(SUM(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^C]', '', 'g'))), 0)"),
          Arel.sql("COALESCE(SUM(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^T]', '', 'g'))), 0)"),
          Arel.sql("COALESCE(SUM(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^G]', '', 'g'))), 0)"),
          Arel.sql("COALESCE(SUM(LENGTH(sequence)), 0)")
        )

      unless row
        puts "[#{processed}/#{total}] #{genome.accession_number}: no chromosome sequences, skipping"
        skipped += 1
        next
      end

      a, c, t, g, seq_len = row
      other = seq_len - a - c - t - g

      genome.update!(
        adenine_count:    a,
        cytosine_count:   c,
        thymine_count:    t,
        guanine_count:    g,
        nucleotide_count: seq_len,
        sequence_length:  seq_len.to_s
      )

      puts "[#{processed}/#{total}] #{genome.accession_number}: len=#{seq_len}, A=#{a}, C=#{c}, T=#{t}, G=#{g}, other=#{other}"
    end

    puts "---"
    puts "Done. Processed=#{processed}, updated=#{processed - skipped}, skipped=#{skipped}"
  end

  desc "Build indexed similarity artifacts for an existing TSV (TSV_PATH=)"
  task convert_similarity_to_json: :environment do
    abort "OUT is no longer supported; artifacts live beside the TSV" if ENV["OUT"].present?
    tsv_path = File.expand_path(ENV.fetch("TSV_PATH") { abort "Missing TSV_PATH=" })
    genome = Genome.find_by(similarity_tsv_path: tsv_path)
    abort "No genome owns this TSV; use genomes:similarity ACCESSION=" unless genome
    puts SimilarityCatalog.build!(genome).inspect
  end

  # ---------------------------------------------------------------------------
  # File-path migration: old cgview_data/similarity_data -> taxonomy-based paths
  # ---------------------------------------------------------------------------

  TAXONOMY_GROUPS = %w[
    bird cetartiodactyla fish fungi insects other_invertebrates
    other_mammals other_vertebrates plants primates rodents
  ].freeze

  desc "Rewrite genome file paths to taxonomy-based structure (DATA_PATH=, DRY_RUN=1)"
  task update_paths: :environment do
    data_path = ENV["DATA_PATH"] || Rails.root.join("data").to_s
    dry_run   = ENV["DRY_RUN"].to_s == "1"
    genomes_path = File.join(data_path, "genomes")

    mapping = {}
    TAXONOMY_GROUPS.each do |taxonomy|
      csv_file = File.join(data_path, "#{taxonomy}.csv")
      unless File.exist?(csv_file)
        warn "Warning: CSV not found: #{csv_file}"
        next
      end
      CSV.foreach(csv_file, headers: true) do |row|
        acc = row["Accession"].to_s.strip
        mapping[acc] = taxonomy if acc.present?
      end
    end
    puts "Loaded #{mapping.size} accession-to-taxonomy mappings"

    rewrite_path = lambda do |old_path, accession|
      return nil if old_path.blank?

      path = old_path.dup
      [ "/home/eponine/Work/euklid/backend/data",
       "/Users/meeko/Work/euklid/backend/data",
       "/home/ubuntu/app/euklid/backend/data" ].each do |old_base|
        path = path.sub(old_base, data_path) if path.start_with?(old_base)
      end

      basename = File.basename(path)
      new_filename =
        if basename.include?("cgview") || basename.end_with?(".json.gz") || basename.end_with?(".json")
          "cgview.json.gz"
        elsif basename.include?("similarity") || basename.end_with?(".tsv")
          "similarity.tsv"
        elsif basename.include?("sourmash") || basename.end_with?(".sig")
          "genome.sig"
        else
          basename
        end

      if path.include?("/cgview_data/") || path.include?("/similarity_data/")
        taxonomy = mapping[accession] || TAXONOMY_GROUPS.find { |t| Dir.exist?(File.join(genomes_path, t, accession)) }
        return File.join(genomes_path, taxonomy, accession, new_filename) if taxonomy
        warn "  Could not determine taxonomy for #{accession}"
        return path
      end

      if path.start_with?(genomes_path)
        parts = path.sub("#{genomes_path}/", "").split("/")
        if parts.size >= 2 && TAXONOMY_GROUPS.include?(parts[0]) && parts[1] == accession
          current_filename = File.basename(path)
          return File.join(genomes_path, parts[0], accession, new_filename) if current_filename != new_filename
          return path
        end
        if parts.size == 2 && TAXONOMY_GROUPS.include?(parts[0])
          return File.join(genomes_path, parts[0], accession, new_filename)
        end
      end

      path
    end

    scope = Genome.where("cgview_json_path IS NOT NULL OR similarity_tsv_path IS NOT NULL OR sourmash_signature_path IS NOT NULL")
    total = scope.count
    updated = 0
    errors = []

    scope.find_each do |genome|
      accession = genome.accession_number
      changes = {}

      %w[cgview_json_path similarity_tsv_path sourmash_signature_path].each do |field|
        old = genome.public_send(field)
        next if old.blank?
        new_path = rewrite_path.call(old, accession)
        next if new_path == old

        if File.exist?(new_path)
          changes[field] = new_path
        else
          errors << "  #{accession}: #{field} target missing: #{new_path}"
        end
      end

      next if changes.empty?

      puts "Updating #{accession} (#{genome.genome_name}):"
      changes.each { |k, v| puts "  #{k}: #{genome.public_send(k)} -> #{v}" }

      unless dry_run
        genome.update!(changes)
        updated += 1
      end
    end

    puts "---"
    puts "Checked: #{total}, updated: #{updated}#{dry_run ? ' (dry-run)' : ''}, unchanged: #{total - updated}"
    if errors.any?
      puts "Warnings (first 10 of #{errors.size}):"
      errors.first(10).each { |e| puts e }
    end
  end

  # ---------------------------------------------------------------------------
  # Path migration: rewrite stale `bioservice/data/...` paths -> `data/...`
  #
  # Background: an earlier version of bioservice/config.py + FileStorage.py
  # resolved data paths relative to `__file__` / cwd, which made
  # `bin/dev` (Procfile.dev `cd`s into bioservice/) write a duplicate
  # `bioservice/data/` tree. Both code paths now anchor at Rails root, but
  # any Genome rows persisted while the bug was active still have absolute
  # paths under `.../bioservice/data/...`. This task rewrites them to the
  # canonical `.../data/...` location, only applying the change when the
  # rewritten file actually exists on disk.
  # ---------------------------------------------------------------------------

  desc "Rewrite stale bioservice/data paths on Genome rows to the canonical data/ tree (DRY_RUN=1)"
  task relocate_paths: :environment do
    dry_run = ENV["DRY_RUN"].to_s == "1"
    legacy_segment = "/bioservice/data/"
    canonical_segment = "/data/"

    fields = %i[cgview_json_path similarity_tsv_path sourmash_signature_path]
    scope = Genome.where(
      fields.map { |f| "#{f} LIKE :p" }.join(" OR "),
      p: "%#{legacy_segment}%"
    )
    total = scope.count
    puts "Found #{total} Genome row(s) with paths under #{legacy_segment}#{dry_run ? ' (dry-run)' : ''}"

    rewritten = skipped = errors = 0
    scope.find_each do |genome|
      changes = {}
      misses = []

      fields.each do |field|
        old = genome.public_send(field)
        next if old.blank? || !old.include?(legacy_segment)

        new_path = old.sub(legacy_segment, canonical_segment)
        if File.exist?(new_path)
          changes[field] = new_path
        else
          misses << "#{field}: target missing on disk -> #{new_path}"
        end
      end

      if changes.empty?
        if misses.any?
          errors += 1
          warn "  [#{genome.accession_number}] no rewritable paths:"
          misses.each { |m| warn "    - #{m}" }
        else
          skipped += 1
        end
        next
      end

      puts "Rewriting #{genome.accession_number} (#{genome.genome_name}):"
      changes.each { |f, v| puts "  #{f}: #{genome.public_send(f)} -> #{v}" }
      misses.each   { |m| puts "  (skip) #{m}" }

      genome.update!(changes) unless dry_run
      rewritten += 1
    end

    puts "---"
    puts "Total candidates: #{total}"
    puts "Rewritten:        #{rewritten}#{dry_run ? ' (dry-run)' : ''}"
    puts "Already canonical: #{skipped}"
    puts "Errors (target missing): #{errors}"
    puts "Re-run without DRY_RUN=1 to apply." if dry_run && rewritten.positive?
  end

  # ---------------------------------------------------------------------------
  # Rebase artifact paths onto a new data root (e.g. moving the data tree out of
  # a project dir into a standalone location). Base-agnostic: it rewrites each
  # stored path from its last `/data/` segment onward onto NEW_ROOT, so it works
  # no matter which old base (legacy euklid, euglid-rails shared, or a stale
  # release-timestamped path) the row currently points at. A change is only
  # applied when the rewritten file actually exists on disk, and paths already
  # under NEW_ROOT are skipped, so it's safe to re-run.
  # ---------------------------------------------------------------------------

  desc "Rebase Genome artifact paths onto a new data root: NEW_ROOT=/abs/path [DRY_RUN=1]"
  task rebase_paths: :environment do
    new_root = (ENV["NEW_ROOT"] || abort("Missing NEW_ROOT=/abs/path")).chomp("/")
    dry_run  = ENV["DRY_RUN"].to_s == "1"
    fields   = %i[cgview_json_path similarity_tsv_path sourmash_signature_path]
    data_seg = "/data/"

    rebase = lambda do |old_path|
      return nil if old_path.blank?
      return nil if old_path.start_with?("#{new_root}/")   # already rebased
      idx = old_path.rindex(data_seg)
      return nil unless idx

      suffix = old_path[(idx + data_seg.length)..]          # e.g. genomes/fungi/GCF_x/cgview.json.gz
      File.join(new_root, suffix)
    end

    scope = Genome.where(fields.map { |f| "#{f} IS NOT NULL" }.join(" OR "))
    total = scope.count
    rewritten = errors = 0
    misses = []

    scope.find_each do |genome|
      changes = {}
      fields.each do |field|
        old = genome.public_send(field)
        new_path = rebase.call(old)
        next if new_path.nil? || new_path == old

        if File.exist?(new_path)
          changes[field] = new_path
        else
          errors += 1
          misses << "#{genome.accession_number} #{field}: target missing -> #{new_path}" if misses.size < 10
        end
      end
      next if changes.empty?

      puts "#{genome.accession_number} (#{genome.genome_name}):"
      changes.each { |f, v| puts "  #{f}: #{genome.public_send(f)} -> #{v}" }
      genome.update!(changes) unless dry_run
      rewritten += 1
    end

    puts "---"
    puts "Genomes scanned: #{total}, rewritten: #{rewritten}#{dry_run ? ' (dry-run)' : ''}, targets missing: #{errors}"
    misses.each { |m| warn "  (missing) #{m}" } if errors.positive?
    puts "Re-run without DRY_RUN=1 to apply." if dry_run && rewritten.positive?
  end

  # ---------------------------------------------------------------------------
  # Filesystem cleanup
  # ---------------------------------------------------------------------------

  desc "Delete genome.fasta[.gz|.fai|.gz.fai] files under data/genomes/<SUBDIR> (SUBDIR=bird default)"
  task :cleanup_fasta, [ :subdir ] => :environment do |_t, args|
    subdir = args[:subdir].presence || ENV["SUBDIR"].presence || "bird"
    root = ENV["DATA_PATH"].presence || Rails.root.join("data").to_s
    target_dir = File.join(root, "genomes", subdir)

    unless Dir.exist?(target_dir)
      puts "Directory not found: #{target_dir}"
      next
    end

    filenames = %w[genome.fasta genome.fasta.gz genome.fasta.fai genome.fasta.gz.fai]
    total_bytes = 0
    deleted = 0
    accessions = 0

    Dir.children(target_dir).sort.each do |accession|
      accession_dir = File.join(target_dir, accession)
      next unless File.directory?(accession_dir)
      accessions += 1

      filenames.each do |name|
        path = File.join(accession_dir, name)
        next unless File.exist?(path)
        size = File.size(path)
        File.delete(path)
        total_bytes += size
        deleted += 1
        puts "  Deleted #{accession}/#{name} (#{size} bytes)"
      end
    end

    puts "---"
    puts "Accessions scanned: #{accessions}"
    puts "Files deleted:      #{deleted}"
    puts "Storage reclaimed:  #{total_bytes} bytes (%.2f GB)" % (total_bytes.to_f / 1024**3)
  end

  # ---------------------------------------------------------------------------
  # Reference annotation audit (read-only)
  #
  # One TSV row per genome from GenomeAnnotationAudit: which backfills have
  # run, whether the genes rows are one per locus on the genome's own contigs,
  # how many coding rows describe a transcript other than the representative,
  # and how much of the protein-coding set has UniProt, GO, domains and Pfam.
  # Run it before and after an annotation backfill to see what changed.
  #
  # Reads each genome's genes and transcripts rows through their genome_id
  # indexes; the whole collection reads both tables once.
  # ---------------------------------------------------------------------------

  desc "Audit reference annotation integrity and coverage per genome (read-only): [ACCESSION=GCF_...[,GCF_...]] [STATUS=complete|all] [LIMIT=n] [OUT=path.tsv]"
  task annotation_audit: :environment do
    status = ENV.fetch("STATUS", "complete")
    scope = Genome.order(:accession_number)
    scope = scope.where(status: status) unless status == "all"
    scope = scope.where(accession_number: ENV["ACCESSION"].split(",").map(&:strip)) if ENV["ACCESSION"].present?
    scope = scope.limit(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?
    genomes = scope.to_a
    abort("No genomes match (STATUS=#{status}#{", ACCESSION=#{ENV['ACCESSION']}" if ENV['ACCESSION'].present?}).") if genomes.empty?

    out_path = ENV["OUT"].presence ||
               Rails.root.join("tmp", "annotation_audit_#{Time.current.strftime('%Y%m%d-%H%M%S')}.tsv").to_s
    FileUtils.mkdir_p(File.dirname(out_path))

    rows = []
    File.open(out_path, "w") do |out|
      out.puts(GenomeAnnotationAudit::COLUMNS.join("\t"))
      genomes.each_with_index do |genome, i|
        row = GenomeAnnotationAudit.new(genome).call
        out.puts(row.values.map { |value| value.to_s.tr("\t\n", "  ") }.join("\t"))
        out.flush
        rows << row
        puts "[#{i + 1}/#{genomes.size}] #{genome.accession_number}: #{row['gene_rows']} gene rows, " \
             "UniProt on #{annotation_audit_share(row['coding_with_uniprot'], row['coding_genes'])} of coding genes"
      end
    end

    puts annotation_audit_summary(rows)
    puts "Wrote #{out_path}"
  end

  desc "Verify reference chromosome completeness: [ACCESSION=] [REFRESH=1] [MARK_FAILED=1] [REBUILD=1] [ASYNC=1]"
  task verify_references: :environment do
    scope = Genome.where(status: ENV["ACCESSION"].present? ? %w[complete failed] : "complete").order(:accession_number)
    scope = scope.where(accession_number: ENV["ACCESSION"].split(",")) if ENV["ACCESSION"].present?
    scope = scope.limit(Integer(ENV["LIMIT"])) if ENV["LIMIT"].present?
    failures = []
    scope.each do |genome|
      begin
        AssemblyMetadataLoader.call(genome) if ENV["REFRESH"] == "1" && genome.chromosomes.exists?
        audit = ReferenceGenomeIntegrity.new(genome.reload).audit(check_artifacts: true)
        puts "#{genome.accession_number}: #{audit['reference_integrity']} — #{audit['reference_integrity_reason']}"
        next unless audit["reference_integrity"] == "failed"

        if ENV["MARK_FAILED"] == "1" || ENV["REBUILD"] == "1"
          genome.update!(status: "failed", message: audit["reference_integrity_reason"])
        end
        if ENV["REBUILD"] == "1"
          outcome = add_reference_genome!(accession: genome.accession_number, paired: genome.paired_accession, force: true)
          if outcome == :enqueued
            puts "#{genome.accession_number}: rebuild queued; run verification again after completion"
          elsif outcome != :built || ReferenceGenomeIntegrity.new(genome.reload).audit(check_artifacts: true)["reference_integrity"] != "verified"
            failures << genome.accession_number
          end
        else
          failures << genome.accession_number
        end
      rescue => e
        warn "#{genome.accession_number}: verification failed: #{e.message}"
        failures << genome.accession_number unless failures.include?(genome.accession_number)
      end
    end
    abort("Reference integrity failures: #{failures.join(', ')}") if failures.any?
  end

  # ---------------------------------------------------------------------------
  # Genome deletion
  # ---------------------------------------------------------------------------

  desc "Delete a genome and its chromosomes/genes/files: ACCESSION= [CONFIRM=1] [KEEP_FILES=1]"
  task delete: :environment do
    accession = ENV["ACCESSION"] || abort("Missing ACCESSION=")
    confirm = ENV["CONFIRM"].to_s == "1"
    keep_files = ENV["KEEP_FILES"].to_s == "1"

    genome = Genome.find_by(accession_number: accession)
    abort("Genome #{accession} not found") unless genome

    chromosome_count = Chromosome.where(genome_accession: accession).count
    gene_count       = Gene.where(genome_accession: accession).count
    related_jobs     = Job.where("reference_accession = :a OR result_accession = :a", a: accession).count

    puts "=" * 60
    puts "GENOME DELETION SUMMARY"
    puts "=" * 60
    puts "Accession:     #{accession}"
    puts "Genome name:   #{genome.genome_name}"
    puts "Common name:   #{genome.common_name || 'N/A'}"
    puts "Chromosomes:   #{chromosome_count}"
    puts "Genes:         #{gene_count}"
    puts "Related jobs:  #{related_jobs}"

    files_to_delete = []
    unless keep_files
      files_to_delete << genome.cgview_json_path      if genome.cgview_json_path.present?
      files_to_delete << genome.similarity_tsv_path   if genome.similarity_tsv_path.present?
      files_to_delete << genome.sourmash_signature_path if genome.sourmash_signature_path.present?
    end

    if files_to_delete.any?
      puts "\nFiles to delete:"
      files_to_delete.each { |p| puts "  - #{p}" }
    end

    unless confirm
      puts "\nWARNING: This cannot be undone."
      print "Type 'DELETE' to confirm: "
      response = $stdin.gets.to_s.strip
      abort("Deletion cancelled.") unless response == "DELETE"
    end

    unless keep_files
      files_to_delete.each do |p|
        next unless File.exist?(p)
        File.delete(p)
        puts "  deleted #{p}"
      end
    end

    Genome.transaction do
      Gene.where(genome_accession: accession).delete_all
      Chromosome.where(genome_accession: accession).delete_all
      genome.destroy!
      if related_jobs.positive?
        Job.where("reference_accession = :a OR result_accession = :a", a: accession)
           .update_all(status: "cancelled",
                       error_message: "Genome was deleted",
                       updated_at: Time.current)
      end
    end

    puts "\nSuccessfully deleted genome #{accession}"
    puts "  removed #{chromosome_count} chromosomes, #{gene_count} genes"
    puts "  cancelled #{related_jobs} related jobs" if related_jobs.positive?
  end

  desc "Retire genomes not on an NCBI Datasets reference list (folder to genomes-suppressed, status suppressed): REFERENCES=/path.tsv [DRY_RUN=1] [MISSING_CSV=path] [FORCE=1]"
  task sync_reference_list: :environment do
    path = ENV["REFERENCES"] || abort("Missing REFERENCES=/path/to/references.tsv")
    abort("Not found: #{path}") unless File.exist?(path)
    dry_run = ENV["DRY_RUN"].to_s == "1"

    entries = ReferenceListReconciler.read(path)
    plan = ReferenceListReconciler.new(entries).plan
    suppressor = GenomeSuppression.default
    to_suppress, to_defer = plan.decisions.partition { |d| d.action == :suppress }

    puts "=" * 70
    puts "REFERENCE LIST SYNC#{dry_run ? ' (DRY RUN — no writes)' : ''}"
    puts "  list:              #{path} (#{entries.size} assemblies)"
    puts "  on the list:       #{plan.kept.size} genome rows"
    puts "  retire now:        #{to_suppress.size} (#{to_suppress.map { |d| d.genome.status || 'nil' }.tally.sort.map { |s, n| "#{s} #{n}" }.join(', ')})"
    puts "  retire when built: #{to_defer.size} complete genome(s) whose replacement is not built yet"
    puts "  not built yet:     #{plan.missing.size} list assemblies (#{plan.missing.count { |m| m.status.nil? }} not in the database)"
    puts "  folders move to:   #{suppressor.suppressed_root}"
    puts "=" * 70

    # A truncated or wrong list would retire most of the site. Every complete
    # genome that leaves now or later counts against the guard.
    complete_total = plan.kept.count { |g| g.status == "complete" } +
                     plan.decisions.count { |d| d.genome.status == "complete" }
    leaving = plan.decisions.count { |d| d.genome.status == "complete" }
    if complete_total.positive? && leaving > complete_total / 2 && ENV["FORCE"].to_s != "1"
      abort("Refusing: #{leaving} of #{complete_total} complete genomes are not on the list. Check the file, or pass FORCE=1.")
    end

    plan.suppressed_on_list.each do |g|
      puts "  [#{g.accession_number}] on the list but suppressed; bring it back with genomes:restore_suppressed ACCESSION=#{g.accession_number}"
    end

    if ENV["MISSING_CSV"].present?
      CSV.open(ENV["MISSING_CSV"], "w") do |csv|
        csv << %w[Accession Paired Status]
        plan.missing.each { |m| csv << [ m.entry.accession, m.entry.paired, m.status ] }
      end
      puts "Wrote #{plan.missing.size} unbuilt assemblies to #{ENV['MISSING_CSV']} (feed it to genomes:ref_annotations)"
    end

    done = failed = 0
    to_defer.each do |d|
      g = d.genome
      puts "  [#{g.accession_number}] stays until #{d.superseded_by} is built (#{d.reason})"
      Genome.where(id: g.id).update_all(superseded_by: d.superseded_by, updated_at: Time.current) unless dry_run
    end
    to_suppress.each do |d|
      g = d.genome
      if dry_run
        puts "  [#{g.accession_number}] would retire (status #{g.status.inspect}): #{d.reason}"
        next
      end
      moved = suppressor.suppress!(Genome.find(g.id), reason: d.reason, superseded_by: d.superseded_by)
      done += 1
      puts "  [#{g.accession_number}] retired (was #{g.status.inspect}, #{moved} folder(s) moved): #{d.reason}"
    rescue => e
      failed += 1
      warn "  [#{g.accession_number}] FAILED: #{e.class}: #{e.message}"
    end

    puts "---"
    puts "Retired: #{done}, deferred: #{to_defer.size}, failed: #{failed}#{dry_run ? ' (dry run)' : ''}"
    puts "Manifest: #{suppressor.manifest_path}" unless dry_run
  end

  desc "Bring back a genome retired by genomes:sync_reference_list (moves its folder back, restores its status): ACCESSION=GCF_..."
  task restore_suppressed: :environment do
    accession = ENV["ACCESSION"] || abort("Missing ACCESSION=")
    genome = Genome.find_by(accession_number: accession) || abort("Genome #{accession} not found")
    status = GenomeSuppression.default.restore!(genome)
    puts "Restored #{accession} (status #{status})"
  end

  # Without ACCESSION, the candidates are genomes with a blank kingdom or a
  # kingdom name in `phylum` (GenomeTaxonomyRepair). Their taxa go to NCBI in
  # batches of 100, so even a full run is a few requests.
  desc "Rewrite blank or shifted taxonomy ranks from NCBI's classification of each genome's taxon: [ACCESSION=GCF_...[,GCF_...]] [DRY_RUN=1]"
  task repair_taxonomy: :environment do
    dry_run = ENV["DRY_RUN"].to_s == "1"
    accessions = ENV["ACCESSION"].to_s.split(",").map(&:strip).reject(&:empty?)
    genomes = if accessions.any?
      Genome.not_suppressed.where(accession_number: accessions).where.not(organism_id: nil)
    else
      GenomeTaxonomyRepair.candidates
    end.order(:accession_number).to_a

    puts "Checking #{genomes.size} genome(s) against NCBI taxonomy#{dry_run ? ' (DRY RUN — no writes)' : ''}"
    changes, unknown = GenomeTaxonomyRepair.new(genomes).plan

    changes.each do |change|
      diff = change.columns.map { |column, value| "#{column} #{change.before[column].inspect} → #{value.inspect}" }
      GenomeTaxonomyRepair.apply!(change) unless dry_run
      puts "  [#{change.genome.accession_number}] #{dry_run ? 'would set' : 'set'} #{diff.join(', ')}"
    end
    unknown.each do |genome|
      puts "  [#{genome.accession_number}] NCBI does not recognise taxon #{genome.organism_id}; left as it is"
    end

    puts "---"
    puts "Changed: #{changes.size}, unchanged: #{genomes.size - changes.size - unknown.size}, " \
         "unknown taxon: #{unknown.size}#{dry_run ? ' (dry run)' : ''}"
  end

  # Every genome's taxon goes to NCBI's name report in batches of 100. New
  # builds get theirs from GenomeOtherNamesJob; this backfills and refreshes.
  desc "Fill each genome's other names (NCBI synonyms and other common names) for search: [ACCESSION=GCF_...[,GCF_...]] [DRY_RUN=1]"
  task refresh_other_names: :environment do
    dry_run = ENV["DRY_RUN"].to_s == "1"
    accessions = ENV["ACCESSION"].to_s.split(",").map(&:strip).reject(&:empty?)
    genomes = Genome.not_suppressed.where.not(organism_id: nil)
    genomes = genomes.where(accession_number: accessions) if accessions.any?
    genomes = genomes.order(:accession_number).to_a

    puts "Fetching NCBI names for #{genomes.size} genome(s)#{dry_run ? ' (DRY RUN — no writes)' : ''}"
    changes = GenomeOtherNames.new(genomes).changes
    changes.each do |genome, value|
      GenomeOtherNames.apply!(genome, value) unless dry_run
      shown = value.to_s.tr("\n", "; ").presence || "(none)"
      puts "  [#{genome.accession_number}] #{genome.species}: #{shown}"
    end
    puts "---"
    puts "Changed: #{changes.size}, unchanged: #{genomes.size - changes.size}#{dry_run ? ' (dry run)' : ''}"
  end

  # ---------------------------------------------------------------------------
  # Bulk CSV imports (add_data.py + chromosome_data.py)
  # ---------------------------------------------------------------------------

  namespace :import_bulk do
    desc "Bulk-import Genome rows from CSV: CSV=/path/to/genome.csv"
    task genomes: :environment do
      csv_path = ENV["CSV"] || abort("Missing CSV=")
      abort("Not found: #{csv_path}") unless File.exist?(csv_path)

      allowed = Genome.column_names - %w[id created_at updated_at]
      parse_dt = ->(v) { v.present? ? (Time.zone.parse(v) rescue nil) : nil }
      norm     = ->(v) { v.in?([ nil, "", "NULL" ]) ? nil : v }

      created = updated = skipped = 0
      batch = []

      CSV.foreach(csv_path, headers: true) do |row|
        row_h = row.to_h.transform_values(&norm)
        if row_h["error_msg"].to_s.include?("Download failed")
          skipped += 1
          next
        end

        existing = Genome.find_by(accession_number: row_h["accession_number"])
        attrs = row_h.slice(*allowed)
        attrs["created_at"] = parse_dt.call(row_h["created_at"]) || Time.current
        attrs["updated_at"] = parse_dt.call(row_h["updated_at"]) || Time.current

        if existing
          existing.update!(attrs.except("accession_number", "created_at"))
          updated += 1
        else
          batch << attrs
        end

        if batch.size >= 500
          Genome.insert_all(batch)
          created += batch.size
          batch.clear
        end
      end

      if batch.any?
        Genome.insert_all(batch)
        created += batch.size
      end

      puts "Imported: created=#{created}, updated=#{updated}, skipped=#{skipped}"
    end

    desc "Bulk-import Chromosome rows from CSV: CSV=/path/to/chromosomes.csv"
    task chromosomes: :environment do
      csv_path = ENV["CSV"] || abort("Missing CSV=")
      abort("Not found: #{csv_path}") unless File.exist?(csv_path)

      norm = ->(v) { v.in?([ nil, "", "NULL" ]) ? nil : v }
      genome_ids = Genome.pluck(:accession_number, :id).to_h

      created = updated = skipped = 0
      batch = []

      CSV.foreach(csv_path, headers: true) do |row|
        row_h = row.to_h.transform_values(&norm)
        chr_acc = row_h["chr_accession"]
        genome_acc = row_h["genome_accession"]
        next skipped += 1 if chr_acc.blank? || genome_acc.blank?

        genome_id = genome_ids[genome_acc]
        unless genome_id
          warn "Genome not found for #{genome_acc}"
          skipped += 1
          next
        end

        attrs = {
          chr_accession:    chr_acc,
          genome_accession: genome_acc,
          genome_id:        genome_id,
          sequence:         row_h["sequence"],
          sequence_length:  row_h["sequence_length"],
          adenine_count:    row_h["adenine_count"],
          cytosine_count:   row_h["cytosine_count"],
          thymine_count:    row_h["thymine_count"],
          guanine_count:    row_h["guanine_count"],
          created_at:       Time.current,
          updated_at:       Time.current
        }.compact

        existing = Chromosome.find_by(chr_accession: chr_acc)
        if existing
          existing.update!(attrs.except(:chr_accession, :created_at))
          updated += 1
        else
          batch << attrs
          if batch.size >= 200
            Chromosome.insert_all(batch)
            created += batch.size
            batch.clear
          end
        end
      end

      if batch.any?
        Chromosome.insert_all(batch)
        created += batch.size
      end

      puts "Imported chromosomes: created=#{created}, updated=#{updated}, skipped=#{skipped}"
    end

    desc "Bulk-import Gene rows from CSV: CSV=/path/to/genes.csv"
    task genes: :environment do
      csv_path = ENV["CSV"] || abort("Missing CSV=")
      abort("Not found: #{csv_path}") unless File.exist?(csv_path)

      norm     = ->(v) { v.in?([ nil, "", "NULL" ]) ? nil : v }
      parse_js = ->(v) { v.present? ? (JSON.parse(v) rescue nil) : nil }

      genome_ids     = Genome.pluck(:accession_number, :id).to_h
      chromosome_ids = Chromosome.pluck(:chr_accession, :id).to_h

      json_fields = %w[go_biological_processes go_cellular_components go_molecular_functions
                       gene_synonyms keywords pathway catalytic_activity
                       disease_association subcellular_location protein_families
                       domains active_sites binding_sites transmembrane_regions
                       signal_peptide pdb_ids interpro_ids pfam_ids ec_numbers]
      allowed = Gene.column_names - %w[id created_at updated_at]

      created = skipped = 0
      seen    = Set.new
      batch   = []

      CSV.foreach(csv_path, headers: true) do |row|
        row_h = row.to_h.transform_values(&norm)

        key = [ row_h["chromosome_accession"], row_h["genome_accession"], row_h["symbol"] ]
        next skipped += 1 unless seen.add?(key)

        genome_id = genome_ids[row_h["genome_accession"]]
        chr_id    = chromosome_ids[row_h["chromosome_accession"]]
        unless genome_id && chr_id
          skipped += 1
          next
        end

        attrs = row_h.slice(*allowed)
        json_fields.each { |f| attrs[f] = parse_js.call(row_h[f]) if row_h.key?(f) }
        %w[start stop gene_id].each { |k| attrs[k] = attrs[k]&.to_i }
        %w[molecular_weight theoretical_pi uv_absorbance].each { |k| attrs[k] = attrs[k]&.to_f }
        attrs["gene_placed"] = (row_h["gene_placed"].to_i == 1) if row_h["gene_placed"].present?
        attrs["genome_id"]     = genome_id
        attrs["chromosome_id"] = chr_id
        attrs["created_at"]    = Time.current
        attrs["updated_at"]    = Time.current
        attrs.compact!

        batch << attrs
        if batch.size >= 500
          Gene.insert_all(batch)
          created += batch.size
          batch.clear
        end
      end

      if batch.any?
        Gene.insert_all(batch)
        created += batch.size
      end

      puts "Imported genes: created=#{created}, skipped=#{skipped}"
    end
  end

  desc "Import chromosome GC/length counts from assembled_chr_gc.csv and refresh genome totals"
  task import_chromosome_gc: :environment do
    csv_path = ENV["CSV"] || abort("Missing CSV=/path/to/assembled_chr_gc.csv")
    abort("Not found: #{csv_path}") unless File.exist?(csv_path)
    norm = ->(v) { v.in?([ nil, "", "NULL" ]) ? nil : v }

    updated = skipped = 0
    CSV.foreach(csv_path, headers: true) do |row|
      row_h = row.to_h.transform_values(&norm)
      chr_acc    = row_h["refseq_accession"]
      genome_acc = row_h["assembly_accession"]
      next skipped += 1 if chr_acc.blank? || genome_acc.blank?

      record = Chromosome.find_by(chr_accession: chr_acc, genome_accession: genome_acc)
      unless record
        skipped += 1
        next
      end

      record.update!(
        sequence_length: row_h["length"],
        adenine_count:   row_h["a_est"],
        cytosine_count:  row_h["c_est"],
        guanine_count:   row_h["g_est"],
        thymine_count:   row_h["t_est"]
      )
      updated += 1
    end

    puts "Updated #{updated} chromosomes (#{skipped} skipped). Refreshing genome totals..."

    ActiveRecord::Base.connection.execute(<<~SQL)
      UPDATE genomes g
         SET nucleotide_count = t.total_length,
             adenine_count    = t.total_a,
             cytosine_count   = t.total_c,
             guanine_count    = t.total_g,
             thymine_count    = t.total_t,
             updated_at       = NOW()
        FROM (
          SELECT genome_id,
                 COALESCE(SUM(sequence_length), 0) AS total_length,
                 COALESCE(SUM(adenine_count),   0) AS total_a,
                 COALESCE(SUM(cytosine_count),  0) AS total_c,
                 COALESCE(SUM(guanine_count),   0) AS total_g,
                 COALESCE(SUM(thymine_count),   0) AS total_t
            FROM chromosomes
           WHERE genome_id IS NOT NULL
           GROUP BY genome_id
        ) t
       WHERE g.id = t.genome_id;
    SQL

    puts "Done."
  end

  # ---------------------------------------------------------------------------
  # Bioservice-backed tasks (add_reference_genome.py, ref_annotations.py, add_yeast.py)
  # ---------------------------------------------------------------------------

  desc "Add a reference genome by accession via the bioservice (blocks; ASYNC=1 to queue): ACCESSION=GCF_... [PAIRED=GCA_...] [ASYNC=1]"
  task add_reference: :environment do
    accession = ENV["ACCESSION"] || abort("Missing ACCESSION=")
    paired    = ENV["PAIRED"].presence
    add_reference_genome!(accession: accession, paired: paired)
  end

  desc "Add yeast (Saccharomyces cerevisiae, GCF_000146045.2) via the bioservice (blocks; ASYNC=1 to queue)"
  task add_yeast: :environment do
    add_reference_genome!(accession: "GCF_000146045.2", paired: nil)
  end

  desc "Bulk-annotate reference genomes from a CSV of accessions: CSV=/path [FIELD=Accession] [PARALLEL=n] [FORCE=1] [ASYNC=1]"
  task ref_annotations: :environment do
    csv_path = ENV["CSV"] || abort("Missing CSV=/path/to/accessions.csv")
    abort("Not found: #{csv_path}") unless File.exist?(csv_path)
    field = ENV["FIELD"].presence || "Accession"

    # Blocking by default: the rake process builds the whole CSV itself,
    # PARALLEL (default 4) accessions at a time. Pass ASYNC=1 to instead enqueue
    # every accession onto the lower-priority `genome_processing_bulk` Sidekiq
    # queue and return immediately — builds then run in workers (four at a time,
    # SIDEKIQ_BULK_CONCURRENCY) without tying up your terminal, and user
    # submissions on `genome_processing` are always served first.
    #
    # Per-accession outcomes are printed as one tagged line each so a long run
    # log greps cleanly: `grep -E '\[[^]]+\] (enqueued|built ok|skipped|FAILED)' run.log`.
    #
    # Read the whole CSV up front, then run ONE batch NCBI pre-filter so
    # ineligible / nonexistent accessions are dropped before any build — instead
    # of paying for a Job row + bioservice call + gate lookup per bad row.
    rows = []
    CSV.foreach(csv_path, headers: true) do |row|
      acc = row[field].to_s.strip
      next if acc.blank?
      rows << { accession: acc, paired: row["Paired"]&.strip }
    end

    eligible, prefiltered = prefilter_accessions(rows.map { |r| r[:accession] })
    if prefiltered.any?
      puts "Pre-filter dropped #{prefiltered.size} accession(s):"
      prefiltered.each { |acc, reason| puts "  [#{acc}] skipped: #{reason}" }
    end

    # One build per current accession: the pre-filter maps a superseded
    # accession to its current version, and the CSV may repeat a row.
    builds = {}
    rows.each do |r|
      build_acc = eligible[r[:accession]]
      builds[build_acc] ||= r[:paired] if build_acc
    end

    report_reference_builds(build_reference_genomes!(builds.to_a), prefiltered)
  end

  desc "Re-annotate every genome whose status isn't complete via the bioservice: [PARALLEL=n] [ASYNC=1] [LIMIT=n] [DRY_RUN=1]"
  task annotate_incomplete: :environment do
    # Candidates: any genome that isn't already complete. `IS DISTINCT FROM` is
    # NULL-safe, so genomes with a NULL status are included. `ineligible` rows
    # were refused by the bioservice assembly-level gate on a previous run —
    # excluding them stops scaffold/contig genomes from being retried forever.
    # `suppressed` rows were retired by genomes:sync_reference_list.
    scope = Genome
      .where("status IS DISTINCT FROM 'complete' AND status IS DISTINCT FROM 'ineligible'")
      .where("status IS DISTINCT FROM ?", GenomeSuppression::STATUS)
      .order(:accession_number)
    scope = scope.limit(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?

    if ENV["DRY_RUN"].to_s == "1"
      scope.pluck(:accession_number, :status).each do |acc, st|
        puts "  #{acc} (status=#{st.inspect})"
      end
      puts "--- #{scope.count} candidate(s)"
      next
    end

    # `add_reference_genome!` re-checks `pipeline_complete?` and skips anything
    # already built, so a genome that's secretly fine costs nothing. Per-accession
    # outcomes print one tagged line each, same as `ref_annotations`.
    #
    # Batch pre-filter first (one NCBI call) so sub-chromosome / superseded rows
    # are dropped before any build is attempted.
    candidates = scope.pluck(:accession_number, :paired_accession)
    eligible, prefiltered = prefilter_accessions(candidates.map(&:first))
    if prefiltered.any?
      puts "Pre-filter dropped #{prefiltered.size} accession(s):"
      prefiltered.each { |acc, reason| puts "  [#{acc}] skipped: #{reason}" }
    end

    builds = {}
    candidates.each do |acc, paired|
      build_acc = eligible[acc]
      builds[build_acc] ||= paired if build_acc
    end

    report_reference_builds(build_reference_genomes!(builds.to_a), prefiltered)
  end

  # ---------------------------------------------------------------------------
  # Matching signatures: genome.sig and proteome.sig
  # ---------------------------------------------------------------------------

  desc "Sketch every complete reference's genome.sig from its reference FASTA and proteome.sig from NCBI's proteins [ACCESSION=a,b] [PARALLEL=4] [FORCE=1] [LIMIT=n]"
  task build_sourmash_signatures: :environment do
    force = ENV["FORCE"].to_s == "1"
    parallel = [ ENV.fetch("PARALLEL", "4").to_i, 1 ].max

    scope = Genome.where(status: "complete").order(:accession_number)
    scope = scope.where(accession_number: ENV["ACCESSION"].split(",").map(&:strip)) if ENV["ACCESSION"].present?
    genomes = scope.to_a
    genomes = genomes.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?
    total = genomes.size

    # The bioservice keeps a genome.sig already sketched from the reference
    # FASTA and an existing proteome.sig, so a rerun only does what is missing.
    puts "Sketching signatures for #{total} genome(s), #{[ parallel, total ].min} at a time#{force ? ' (force=on)' : ''}"
    queue = Queue.new
    genomes.each_with_index { |genome, index| queue << [ index, genome ] }
    lock = Mutex.new
    failed = []
    Array.new([ parallel, total ].min) do
      Thread.new do
        loop do
          index, genome = queue.pop(true)
          started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
          result = ActiveRecord::Base.connection_pool.with_connection { build_sourmash_signature!(genome, force: force) }
          elapsed = format_elapsed(Process.clock_gettime(Process::CLOCK_MONOTONIC) - started)
          lock.synchronize do
            if result[:ok]
              puts "[#{index + 1}/#{total}] #{genome.accession_number}: ok in #{elapsed}"
            else
              failed << genome.accession_number
              warn "[#{index + 1}/#{total}] #{genome.accession_number}: FAILED after #{elapsed}: #{result[:error]}"
            end
          end
        rescue ThreadError
          break
        end
      end
    end.each(&:join)

    puts "---"
    puts "Signatures: ok=#{total - failed.size}, failed=#{failed.size}, total=#{total}"
    puts "Failed: #{failed.join(',')}" if failed.any?
  end

  # ---------------------------------------------------------------------------
  # Persistent reference artifacts only (no chromosome/gene persistence)
  # ---------------------------------------------------------------------------

  desc "Build missing CGView, similarity and sourmash files for complete genomes only [ACCESSION=] [LIMIT=n] [PARALLEL=n] [DRY_RUN=1]"
  task build_missing_reference_artifacts: :environment do
    dry_run = ENV["DRY_RUN"].to_s == "1"
    parallel = [ ENV.fetch("PARALLEL", "1").to_i, 1 ].max

    scope = Genome.where(status: "complete").order(:accession_number)
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?

    genomes = scope.to_a.select { |genome| missing_reference_artifacts(genome).any? }
    genomes = genomes.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?
    total = genomes.size

    puts "Building missing reference artifacts for #{total} complete genome(s)#{dry_run ? ' (dry run)' : ''}"
    puts "The task updates only cgview_json_path, similarity_tsv_path and sourmash_signature_path."
    puts "Concurrency: #{[ parallel, total ].min} genome(s) at a time" unless dry_run || total.zero?

    if parallel > 1
      puts "MMseqs2 searches are serialized by default; set MMSEQS_MAX_CONCURRENT and MMSEQS_THREADS in the bioservice .env to tune."
    end

    if dry_run
      genomes.each_with_index do |genome, index|
        missing = missing_reference_artifacts(genome)
        prefix = "[#{index + 1}/#{total}] #{genome.accession_number}"
        puts "#{prefix}: would build #{missing.join(', ')}"
      end
      puts "---"
      puts "Reference artifacts: built=0, failed=0, total=#{total} (dry run)"
      next
    end

    outcomes = build_reference_artifacts_concurrently(genomes, parallel: parallel)
    built = outcomes.count { |outcome| outcome == :built }
    failed = outcomes.count { |outcome| outcome == :failed }

    puts "---"
    puts "Reference artifacts: built=#{built}, failed=#{failed}, total=#{total}"
    abort("#{failed} genome artifact build(s) failed") if failed.positive?
  end

  # ---------------------------------------------------------------------------
  # Partial-refresh / backfill tasks (per-accession, DB-only)
  #
  # These mirror the three logical "slices" of the reference-genome pipeline so
  # you can update just one slice without re-downloading from NCBI or re-running
  # UniProt enrichment. All three read from Postgres only — they expect that
  # `rake genomes:add_reference` has run at least once for the given accession.
  #
  #   update_chromosomes  -> per-Chromosome row (sequence_length + ATCG)
  #   update_genes        -> gene-type counts on the Genome row, from Gene rows
  #   update_summary      -> the Genome row itself (counts + ATCG aggregates)
  #
  # Use `update_summary` as a convenient "do all three" wrapper — it re-runs
  # update_chromosomes and update_genes internally, then rolls everything up
  # onto the Genome row.
  # ---------------------------------------------------------------------------

  desc "Backfill per-Chromosome sequence_length + ATCG from stored sequences: ACCESSION=GCF_..."
  task update_chromosomes: :environment do
    accession = ENV["ACCESSION"] || abort("Missing ACCESSION=")
    genome = Genome.find_by(accession_number: accession) || abort("No Genome row for #{accession}")

    chroms = Chromosome.where(genome_id: genome.id).where.not(sequence: nil)
    total = chroms.count
    if total.zero?
      abort "No chromosome rows with sequences for #{accession}. Run `rake genomes:add_reference ACCESSION=#{accession}` first."
    end

    puts "[#{accession}] refreshing per-chromosome counts for #{total} row(s) from stored sequences..."

    processed = 0
    chroms.find_each(batch_size: 50) do |chrom|
      processed += 1

      row = Chromosome.where(id: chrom.id).pick(
        Arel.sql("COALESCE(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^A]', '', 'g')), 0)"),
        Arel.sql("COALESCE(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^C]', '', 'g')), 0)"),
        Arel.sql("COALESCE(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^T]', '', 'g')), 0)"),
        Arel.sql("COALESCE(LENGTH(REGEXP_REPLACE(UPPER(sequence), '[^G]', '', 'g')), 0)"),
        Arel.sql("COALESCE(LENGTH(sequence), 0)")
      )
      a, c, t, g, seq_len = row

      chrom.update!(
        sequence_length: seq_len,
        adenine_count:   a,
        cytosine_count:  c,
        thymine_count:   t,
        guanine_count:   g
      )

      puts "  [#{processed}/#{total}] #{chrom.chr_accession}: len=#{seq_len}, A=#{a}, C=#{c}, T=#{t}, G=#{g}"
    end

    puts "[#{accession}] done. #{processed} chromosome row(s) updated."
  end

  desc "Recompute gene-type counts on the Genome row from stored Gene rows: ACCESSION=GCF_..."
  task update_genes: :environment do
    accession = ENV["ACCESSION"] || abort("Missing ACCESSION=")
    genome = Genome.find_by(accession_number: accession) || abort("No Genome row for #{accession}")

    counts = apply_gene_counts!(genome)
    if counts[:genes].zero?
      puts "[#{accession}] no Gene rows found. Zeroed all gene-count columns."
    end

    puts "[#{accession}] gene counts refreshed:"
    puts "  total:          #{counts[:genes]}"
    puts "  protein_coding: #{counts[:protein_coding]}"
    puts "  non_coding:     #{counts[:non_coding]}"
    puts "  pseudogene:     #{counts[:pseudogene]}"
    puts "  other_genes:    #{counts[:other_genes]}"
  end

  desc "Refresh the Genome row from stored Chromosome/Gene rows (runs update_chromosomes + update_genes): ACCESSION=GCF_..."
  task update_summary: :environment do
    accession = ENV["ACCESSION"] || abort("Missing ACCESSION=")
    genome = Genome.find_by(accession_number: accession) || abort("No Genome row for #{accession}")

    # First, make sure per-chromosome ATCG/length are in sync. Safe to re-run —
    # it's idempotent. Swallow the abort if no chromosome sequences exist so
    # update_summary can still refresh the gene counts / chromosome_count.
    begin
      Rake::Task["genomes:update_chromosomes"].reenable
      Rake::Task["genomes:update_chromosomes"].invoke
    rescue SystemExit
      puts "[#{accession}] (no chromosome sequences to re-count; continuing)"
    end

    # Aggregate per-chromosome ATCG into Genome row totals. Postgres SUM()
    # returns a BigDecimal for bigint columns, so coerce to Integer to avoid
    # "12157105.0" showing up in the `sequence_length` string column.
    totals = Chromosome.where(genome_id: genome.id).pick(
      Arel.sql("COALESCE(COUNT(*), 0)"),
      Arel.sql("COALESCE(SUM(sequence_length), 0)"),
      Arel.sql("COALESCE(SUM(adenine_count), 0)"),
      Arel.sql("COALESCE(SUM(cytosine_count), 0)"),
      Arel.sql("COALESCE(SUM(thymine_count), 0)"),
      Arel.sql("COALESCE(SUM(guanine_count), 0)")
    ) || [ 0, 0, 0, 0, 0, 0 ]
    chr_count, seq_len, a, c, t, g = totals.map(&:to_i)

    gene_counts = gene_counts_for(genome)

    # write_attribute (not update!): `Genome#genes=` is shadowed by the
    # has_many :genes association setter.
    apply_columns!(genome, {
      chromosome_count: chr_count,
      sequence_length:  seq_len.to_s,
      adenine_count:    a,
      cytosine_count:   c,
      thymine_count:    t,
      guanine_count:    g,
      # `nucleotide_count` is non-ACTG: N, softmasked lowercase, ambiguity codes.
      # Matches bioservice/pipelines/reference_genome._compute_nucleotide_counts.
      nucleotide_count: [ seq_len - a - c - t - g, 0 ].max,
      genes:            gene_counts[:genes],
      protein_coding:   gene_counts[:protein_coding],
      non_coding:       gene_counts[:non_coding],
      pseudogene:       gene_counts[:pseudogene],
      other_genes:      gene_counts[:other_genes],
      status:           (genome.status.presence || "complete")
    })

    puts "[#{accession}] summary refreshed:"
    puts "  chromosomes:    #{chr_count}"
    puts "  sequence_length: #{seq_len}"
    puts "  A=#{a}, C=#{c}, T=#{t}, G=#{g}, other=#{[ seq_len - a - c - t - g, 0 ].max}"
    puts "  genes: #{gene_counts[:genes]} (pc=#{gene_counts[:protein_coding]}, nc=#{gene_counts[:non_coding]}, pseudo=#{gene_counts[:pseudogene]}, other=#{gene_counts[:other_genes]})"
    puts "  NOTE: this task does not refresh species/taxonomy/common_name from NCBI."
    puts "        Re-run `rake genomes:add_reference ACCESSION=#{accession}` for those."
  end

  # ---------------------------------------------------------------------------
  # Audit + repair: bring every Genome row up to a fully-built state
  # ---------------------------------------------------------------------------
  #
  # Idempotent, production-safe sweep over the whole `genomes` table. For each
  # row it derives what's missing and runs ONLY the missing steps, reusing the
  # same helpers/services as the normal build path so nothing is duplicated:
  #
  #   * `genome_repair_status`     — pure-read audit of rows + on-disk artifacts
  #   * `apply_gene_counts!`       — refill the five gene-count columns from Gene rows
  #   * `build_sourmash_signature!`— (re)generate genome.sig via the bioservice
  #   * `rename_genome_accession!` — adopt NCBI's current accession, in place & safely
  #   * `prefilter_accessions`     — one NCBI batch call: assembly-level gate + current accession
  #   * `add_reference_genome!`    — the source-of-truth build (download/import/similarity/…)
  #
  # Complete genomes (`status == "complete"`): verify all derived data exists.
  # Cheap fixes (gene counts, sourmash) always run. Regenerating similarity.tsv
  # or busco_score requires a full reference rebuild (NCBI re-download + MMseqs2
  # all-vs-all), so those are only triggered with REBUILD_SIMILARITY=1 — otherwise
  # they're reported as missing.
  #
  # Incomplete genomes: batch-checked against NCBI. Only Chromosome / Complete
  # Genome assemblies are processed; anything else is skipped and logged. When
  # NCBI has a newer current accession the row is renamed in place (only if no
  # other row already holds it), then the missing build steps are run.
  #
  # Duplicate prevention is inherited from the build path: Genome.accession_number,
  # Chromosome.chr_accession, and the partial unique index on
  # genes(genome_id, transcript_accession) mean re-runs never duplicate rows;
  # signatures/similarity/cgview artifacts are keyed by accession on disk.
  #
  # Flags:
  #   DRY_RUN=1            report what would change; never writes or generates.
  #   REBUILD_SIMILARITY=1 allow full rebuilds to regenerate similarity/busco.
  #   ASYNC=1              enqueue incomplete builds onto genome_processing_bulk.
  #   LIMIT=n              only process the first n genomes (by accession).
  desc "Audit + repair derived data for every Genome that is not suppressed (idempotent). [DRY_RUN=1] [REBUILD_SIMILARITY=1] [ASYNC=1] [LIMIT=n]"
  task repair_missing_data: :environment do
    dry_run       = ENV["DRY_RUN"].to_s == "1"
    allow_rebuild = ENV["REBUILD_SIMILARITY"].to_s == "1"

    scope = Genome.where("status IS DISTINCT FROM ?", GenomeSuppression::STATUS).order(:accession_number)
    scope = scope.limit(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?
    genomes = scope.to_a
    total = genomes.size

    puts "=" * 70
    puts "GENOME REPAIR SWEEP#{dry_run ? ' (DRY RUN — no writes)' : ''}"
    puts "  genomes to check:   #{total}"
    puts "  full rebuilds:      #{allow_rebuild ? 'enabled (REBUILD_SIMILARITY=1)' : 'disabled (report only)'}"
    puts "  incomplete builds:  #{ENV['ASYNC'].to_s == '1' ? 'async (Sidekiq)' : 'synchronous inline'}"
    puts "=" * 70

    # One NCBI batch call for every incomplete genome up front (assembly-level
    # gate + superseded->current accession mapping), exactly like
    # annotate_incomplete — cheaper than one summary call per row.
    incomplete_accessions = genomes.reject { |g| g.status == "complete" }.map(&:accession_number)
    eligible, prefiltered = prefilter_accessions(incomplete_accessions)
    if prefiltered.any?
      puts "Pre-filter dropped #{prefiltered.size} incomplete accession(s) (will be skipped)."
    end

    summary = Hash.new(0)

    genomes.each_with_index do |genome, idx|
      prefix = "[#{idx + 1}/#{total}] #{genome.accession_number}"
      begin
        if genome.status == "complete"
          repair_complete_genome!(genome, dry_run: dry_run, allow_rebuild: allow_rebuild,
                                  prefix: prefix, summary: summary)
        else
          repair_incomplete_genome!(genome, eligible: eligible, prefiltered: prefiltered,
                                    dry_run: dry_run, prefix: prefix, summary: summary)
        end
      rescue StandardError => e
        summary[:failed] += 1
        warn "#{prefix}: ERROR #{e.class}: #{e.message}"
      end
    end

    puts "=" * 70
    puts "REPAIR SUMMARY#{dry_run ? ' (DRY RUN)' : ''}"
    puts "  checked:                 #{total}"
    puts "  complete & already OK:   #{summary[:complete_ok]}"
    puts "  complete & repaired:     #{summary[:complete_repaired]}"
    puts "    - gene counts filled:  #{summary[:gene_counts_filled]}"
    puts "    - sourmash generated:  #{summary[:sourmash_built]}"
    puts "    - sourmash failed:     #{summary[:sourmash_failed]}"
    puts "    - full rebuilds run:   #{summary[:rebuilt]}"
    puts "    - heavy fixes skipped: #{summary[:heavy_skipped]} (re-run with REBUILD_SIMILARITY=1)"
    puts "  incomplete built:        #{summary[:incomplete_built]}"
    puts "  incomplete enqueued:     #{summary[:incomplete_enqueued]}"
    puts "  incomplete would-build:  #{summary[:incomplete_would_build]}" if dry_run
    puts "  accession updates:       #{summary[:accession_updated]}"
    puts "  accession collisions:    #{summary[:accession_collision]}"
    puts "  skipped (ineligible):    #{summary[:incomplete_skipped]}"
    puts "  failed:                  #{summary[:failed]}"
    puts "Re-run without DRY_RUN=1 to apply." if dry_run
  end

  # ---------------------------------------------------------------------------
  # Gene-structure enrichment (exons / introns / CDS / UTRs)
  #
  # The reference build downloads an assembly's GFF3, mines it for gene IDs, and
  # discards it — so a Gene row carries one start/stop and no transcript model.
  # This pass re-downloads ONLY the GFF3 (a few MB, no FASTA), walks the
  # ID/Parent feature graph, and loads the result into `transcripts`.
  #
  # Nothing new is retained on disk: the GFF3 lives in a scratch dir for the
  # duration of the parse, and `transcripts.jsonl` is deleted by the ingester.
  # `cgview.json.gz` is NOT rewritten — the viewer fetches exon detail per
  # visible window from GET /api/genomes/:accession/gene_structures.
  #
  # Re-running is a full replace for that genome, so it is safe to re-run after
  # NCBI publishes a new annotation release.
  # ---------------------------------------------------------------------------
  desc "Load exon/intron structure from NCBI GFF3 into transcripts: [ACCESSION=GCF_...] [LIMIT=n] [FORCE=1] [DRY_RUN=1]"
  task gene_structures: :environment do
    dry_run = ENV["DRY_RUN"].to_s == "1"
    force   = ENV["FORCE"].to_s == "1"

    scope = Genome.where(status: "complete").order(:accession_number)
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?

    genomes = scope.to_a
    unless force
      # Skip genomes that already have transcripts, so a bulk run is resumable.
      enriched = Transcript.where(genome_id: genomes.map(&:id)).distinct.pluck(:genome_id).to_set
      skipped  = genomes.count { |g| enriched.include?(g.id) }
      genomes  = genomes.reject { |g| enriched.include?(g.id) }
      puts "Skipping #{skipped} genome(s) that already have transcripts (FORCE=1 to rebuild)" if skipped.positive?
    end
    genomes = genomes.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?

    total = genomes.size
    if total.zero?
      puts "No genomes to enrich."
      next
    end

    puts "Loading gene structures for #{total} genome(s)#{dry_run ? ' (dry run)' : ''}"

    if dry_run
      genomes.each_with_index do |genome, i|
        puts "[#{i + 1}/#{total}] #{genome.accession_number} (#{genome.genome_name}): " \
             "#{genome.chromosomes.count} contigs, #{genome.genes.count} genes"
      end
      puts "Re-run without DRY_RUN=1 to apply."
      next
    end

    enriched_count = 0
    failed = []

    genomes.each_with_index do |genome, i|
      prefix = "[#{i + 1}/#{total}] #{genome.accession_number}"
      started = Process.clock_gettime(Process::CLOCK_MONOTONIC)

      begin
        result = load_gene_structures!(genome)
        elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
        puts "#{prefix}: #{result.inserted} transcripts in #{format_elapsed(elapsed)}"
        puts "  #{result.skipped_no_gene} with no matching Gene row" if result.skipped_no_gene.positive?
        puts "  #{result.skipped_no_chromosome} with no matching Chromosome row" if result.skipped_no_chromosome.positive?
        enriched_count += 1
      rescue StandardError => e
        elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
        warn "#{prefix}: FAILED after #{format_elapsed(elapsed)}: #{e.class}: #{e.message}"
        failed << genome.accession_number
      end
    end

    puts "---"
    puts "Gene structures: enriched=#{enriched_count}, failed=#{failed.size}, total=#{total}"
    abort("Failed: #{failed.join(', ')}") if failed.any?
  end

  # ---------------------------------------------------------------------------
  # Assembly metadata backfill (chromosome names, assembly and annotation stats)
  #
  # The reference build reads NCBI's assembly report and sequence report for
  # every genome and, from 2026-09-18, records what they carry: assembly_stats /
  # assembly_info / annotation_info / annotation_release on the genome row and
  # name / ucsc_name / genbank_accession / role / assembly_unit / molecule_type
  # on each chromosome. Genomes built before then have none of it, and this
  # pass fills it in: two small `datasets summary` calls per genome through the
  # bioservice, no package download, no files, nothing under data/genomes/.
  #
  # `cgview.json.gz` is NOT rewritten — the viewer labels its contigs from the
  # `contigs` list GET /api/genome now returns, so old and new maps alike show
  # chromosome names once the rows are filled.
  #
  # Re-running is a straight overwrite for that genome, so it is safe to re-run
  # after NCBI publishes a new annotation release.
  # ---------------------------------------------------------------------------
  desc "Record NCBI assembly/annotation metadata and chromosome names: [ACCESSION=GCF_...] [LIMIT=n] [FORCE=1] [DRY_RUN=1]"
  task assembly_metadata: :environment do
    dry_run = ENV["DRY_RUN"].to_s == "1"
    force   = ENV["FORCE"].to_s == "1"

    scope = Genome.where(status: "complete").order(:accession_number)
    scope = scope.where(accession_number: ENV["ACCESSION"]) if ENV["ACCESSION"].present?

    genomes = scope.to_a
    unless force
      # Skip genomes that already carry the metadata, so a bulk run is resumable.
      done    = genomes.select { |g| g.assembly_metadata? && g.chromosome_names? && ReferenceGenomeIntegrity.new(g).manifest? }
      genomes -= done
      puts "Skipping #{done.size} genome(s) that already have assembly metadata (FORCE=1 to refresh)" if done.any?
    end
    genomes = genomes.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?

    total = genomes.size
    if total.zero?
      puts "No genomes to enrich."
      next
    end

    puts "Loading assembly metadata for #{total} genome(s)#{dry_run ? ' (dry run)' : ''}"

    if dry_run
      genomes.each_with_index do |genome, i|
        puts "[#{i + 1}/#{total}] #{genome.accession_number} (#{genome.genome_name}): " \
             "#{genome.chromosomes.count} contigs, " \
             "#{genome.assembly_metadata? ? 'has' : 'no'} assembly stats, " \
             "#{genome.chromosomes.where(name: nil).count} unnamed"
      end
      puts "Re-run without DRY_RUN=1 to apply."
      next
    end

    enriched_count = 0
    failed = []

    genomes.each_with_index do |genome, i|
      prefix = "[#{i + 1}/#{total}] #{genome.accession_number}"
      started = Process.clock_gettime(Process::CLOCK_MONOTONIC)

      begin
        result = AssemblyMetadataLoader.call(genome)
        elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
        puts "#{prefix}: #{result.chromosomes_updated} contig(s) named, " \
             "release=#{result.annotation_release.presence || '-'} in #{format_elapsed(elapsed)}"
        puts "  from paired assembly #{result.source_accession}" if result.source_accession != genome.accession_number
        if result.chromosomes_unmatched.any?
          puts "  #{result.chromosomes_unmatched.size} contig(s) not in the sequence report: " \
               "#{result.chromosomes_unmatched.first(5).join(', ')}#{result.chromosomes_unmatched.size > 5 ? ', …' : ''}"
        end
        enriched_count += 1
      rescue StandardError => e
        elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
        warn "#{prefix}: FAILED after #{format_elapsed(elapsed)}: #{e.class}: #{e.message}"
        failed << genome.accession_number
      end
    end

    puts "---"
    puts "Assembly metadata: enriched=#{enriched_count}, failed=#{failed.size}, total=#{total}"
    abort("Failed: #{failed.join(', ')}") if failed.any?
  end

  # ---------------------------------------------------------------------------
  # Gene records: rebuild every gene row from the assembly's own annotation
  #
  # One row per GFF3 locus, keyed on (genome, contig, GeneID), carrying its
  # representative transcript (MANE Select > RefSeq Select > longest CDS) with
  # that transcript's mRNA and protein, UniProt function from Swiss-Prot or
  # TrEMBL, InterPro domains precalculated on the protein itself, and GO. It
  # replaces the rows the product-report build made, which on 2026-09-29
  # described a non-representative isoform for 43% of human coding genes and
  # carried UniProt for 0.4% of coding genes across the collection.
  #
  # The bioservice pass (pipelines/gene_records.py) runs on the pipeline host:
  # it downloads the GFF3, RNA and protein FASTA only, and streams the taxon's
  # UniProt entries and UniParc matches. Rails then upserts the rows on the
  # locus key, retires the rows it no longer produces (moving their
  # interactions and metabolite links to the gene's new row), reloads
  # `transcripts`, and records when and from what the genome was rebuilt. The
  # map's gene features are rebuilt from the same records unless KEEP_MAP=1.
  #
  # Most of a genome's time is EBI's UniProt and UniParc streams (human: about
  # 11 and 20+ minutes on 2026-09-29), which wait on EBI rather than on either
  # host, so PARALLEL=n genomes run at once (default 1). Every row is rewritten,
  # which leaves a dead copy of each until VACUUM, so genomes run in batches of
  # VACUUM_EVERY (default 100, 0 for one batch) with `genes` and `transcripts`
  # vacuumed between batches. Resumable: a genome with annotation_refreshed_at
  # set is skipped unless FORCE=1.
  # ---------------------------------------------------------------------------
  desc "Rebuild every gene row from the assembly's own annotation, with UniProt and InterPro function: [ACCESSION=GCF_...[,GCF_...]] [LIMIT=n] [PARALLEL=n] [FORCE=1] [KEEP_MAP=1] [VACUUM_EVERY=100] [DRY_RUN=1]"
  task refresh_annotation: :environment do
    dry_run      = ENV["DRY_RUN"].to_s == "1"
    force        = ENV["FORCE"].to_s == "1"
    keep_map     = ENV["KEEP_MAP"].to_s == "1"
    parallel     = [ ENV.fetch("PARALLEL", "1").to_i, 1 ].max
    vacuum_every = ENV.fetch("VACUUM_EVERY", "100").to_i

    # Each worker ingests on its own connection, and the main thread vacuums.
    pool = ActiveRecord::Base.connection_pool.size
    if parallel > 1 && parallel >= pool
      capped = [ pool - 1, 1 ].max
      puts "PARALLEL=#{parallel} needs #{parallel + 1} database connections and the pool has #{pool} " \
           "(RAILS_MAX_THREADS); running #{capped} at a time."
      parallel = capped
    end

    scope = Genome.where(status: "complete").order(:accession_number)
    scope = scope.where(accession_number: ENV["ACCESSION"].split(",").map(&:strip)) if ENV["ACCESSION"].present?
    scope = scope.where(annotation_refreshed_at: nil) unless force
    genomes = scope.to_a
    genomes = genomes.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?

    total = genomes.size
    if total.zero?
      puts "No genomes to refresh#{force ? '' : ' (FORCE=1 to rebuild ones already refreshed)'}."
      next
    end

    puts "Refreshing gene records for #{total} genome(s)#{dry_run ? ' (dry run)' : ''}" \
         "#{parallel > 1 ? ", #{parallel} at a time" : ''}#{keep_map ? ' — leaving cgview.json.gz alone' : ''}"

    if dry_run
      genomes.each_with_index do |genome, i|
        puts "[#{i + 1}/#{total}] #{genome.accession_number} (#{genome.genome_name}): " \
             "#{genome.genes.count} gene rows now, NCBI counts #{genome.read_attribute(:genes) || '?'}"
      end
      puts "Re-run without DRY_RUN=1 to apply."
      next
    end

    outcomes = {}
    batch_size = vacuum_every.positive? ? vacuum_every : total
    genomes.each_with_index.each_slice(batch_size) do |batch|
      outcomes.merge!(refresh_gene_records_concurrently(batch, total: total, parallel: parallel, keep_map: keep_map))
      next if batch.last.last + 1 >= total || !vacuum_every.positive?

      vacuum_started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
      ActiveRecord::Base.connection.execute("VACUUM (ANALYZE) genes, transcripts")
      puts "  vacuumed genes and transcripts in " \
           "#{format_elapsed(Process.clock_gettime(Process::CLOCK_MONOTONIC) - vacuum_started)}"
    end

    failed = outcomes.select { |_, outcome| outcome == :failed }.keys
    puts "---"
    puts "Gene records: refreshed=#{outcomes.count { |_, o| o == :refreshed }}, failed=#{failed.size}, total=#{total}"
    abort("Failed: #{failed.join(', ')}") if failed.any?
  end

  # ---------------------------------------------------------------------------
  # Gene link-outs from NCBI's gene reports
  #
  # The gene-record pass keeps three identifiers from each gene's NCBI report
  # that the GFF3 Dbxref often lacks: the nomenclature authority's ID (SGD for
  # yeast, whose GFF3 carries it on 58 of 6,477 loci), Ensembl's gene ID
  # (human's GFF3 carries none) and membership of an NCBI Ortholog group. The
  # gene card links them. Genomes refreshed before it kept them get them here:
  # the bioservice re-reads only the gene reports, with no package download and
  # no UniProt or UniParc, and GeneXrefMerger adds them to `genes.xrefs`
  # without overwriting what the GFF3 gave.
  #
  # NCBI answers a few thousand GeneIDs a second, so a genome takes about a
  # minute; PARALLEL=n runs n at once. Only rows whose links change are
  # rewritten, and `genes` is vacuumed every VACUUM_EVERY genomes (default 100,
  # 0 for never). Resumable: a genome whose annotation_sources records
  # `gene_xrefs` (this pass, or a gene-record pass that kept them) is skipped
  # unless FORCE=1.
  # ---------------------------------------------------------------------------
  desc "Add NCBI gene-report link-outs (SGD and other nomenclature authorities, Ensembl, NCBI Orthologs) to existing gene rows: [ACCESSION=GCF_...[,GCF_...]] [LIMIT=n] [PARALLEL=n] [FORCE=1] [VACUUM_EVERY=100] [DRY_RUN=1]"
  task gene_xrefs: :environment do
    dry_run      = ENV["DRY_RUN"].to_s == "1"
    force        = ENV["FORCE"].to_s == "1"
    parallel     = [ ENV.fetch("PARALLEL", "1").to_i, 1 ].max
    vacuum_every = ENV.fetch("VACUUM_EVERY", "100").to_i

    pool = ActiveRecord::Base.connection_pool.size
    if parallel > 1 && parallel >= pool
      capped = [ pool - 1, 1 ].max
      puts "PARALLEL=#{parallel} needs #{parallel + 1} database connections and the pool has #{pool} " \
           "(RAILS_MAX_THREADS); running #{capped} at a time."
      parallel = capped
    end

    scope = Genome.where(status: "complete").order(:accession_number)
    scope = scope.where(accession_number: ENV["ACCESSION"].split(",").map(&:strip)) if ENV["ACCESSION"].present?
    scope = scope.where("NOT (COALESCE(annotation_sources, '{}'::jsonb) ? 'gene_xrefs')") unless force
    genomes = scope.to_a
    genomes = genomes.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?

    total = genomes.size
    if total.zero?
      puts "No genomes need gene link-outs#{force ? '' : ' (FORCE=1 to redo ones already done)'}."
      next
    end

    puts "Adding gene link-outs for #{total} genome(s)#{dry_run ? ' (dry run)' : ''}" \
         "#{parallel > 1 ? ", #{parallel} at a time" : ''}"
    if dry_run
      genomes.each_with_index do |genome, i|
        puts "[#{i + 1}/#{total}] #{genome.accession_number} (#{genome.genome_name}): " \
             "#{genome.genes.where.not(gene_id: nil).distinct.count(:gene_id)} GeneIDs"
      end
      puts "Re-run without DRY_RUN=1 to apply."
      next
    end

    outcomes = {}
    batch_size = vacuum_every.positive? ? vacuum_every : total
    genomes.each_with_index.each_slice(batch_size) do |batch|
      outcomes.merge!(gene_xrefs_concurrently(batch, total: total, parallel: parallel))
      next if batch.last.last + 1 >= total || !vacuum_every.positive?

      vacuum_started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
      ActiveRecord::Base.connection.execute("VACUUM (ANALYZE) genes")
      puts "  vacuumed genes in #{format_elapsed(Process.clock_gettime(Process::CLOCK_MONOTONIC) - vacuum_started)}"
    end

    failed = outcomes.select { |_, outcome| outcome == :failed }.keys
    puts "---"
    puts "Gene link-outs: done=#{outcomes.count { |_, o| o == :done }}, failed=#{failed.size}, total=#{total}"
    abort("Failed: #{failed.join(', ')}") if failed.any?
  end

  # ---------------------------------------------------------------------------
  # Eukaryote map conventions
  #
  # Reference maps built before 5 October 2026 draw a GC skew plot and file
  # protein-coding genes under "CDS - FWD" and "CDS - REV", two bacterial
  # conventions (review §1.3). Skew locates a bacterium's replication origin
  # and terminus, and a eukaryotic chromosome fires hundreds of origins;
  # protein-coding loci are gene loci, not CDSs, and the track's two rows
  # already show the strand. New builds and gene-record rewrites follow the
  # new rules. This pass applies them to every stored map: the bioservice
  # (`POST /process/tidy-map`, services/cgview_gene_features.tidy_map) drops the
  # skew plot, its track and its legend entries, renames the protein-coding
  # entries to "Protein-coding (+ strand)" and "Protein-coding (− strand)", and
  # gives every legend entry the shared colour and order (`LEGEND_SWATCHES`):
  # the old builder dealt colours out in the order families turned up, so tRNA
  # and rRNA shared a colour with another family on two maps in three. The file
  # is rewritten atomically, and only when something changes, so the pass is
  # safe to rerun.
  #
  # Covers every genome with a stored map, whatever its status; STATUS narrows
  # it.
  # ---------------------------------------------------------------------------
  desc "Bring stored maps to the eukaryote conventions (no GC skew; protein-coding genes as + and − strand, not CDS - FWD/REV; one legend palette and order): [ACCESSION=GCF_...[,GCF_...]] [STATUS=complete] [LIMIT=n] [PARALLEL=n] [DRY_RUN=1]"
  task tidy_maps: :environment do
    dry_run  = ENV["DRY_RUN"].to_s == "1"
    parallel = [ ENV.fetch("PARALLEL", "1").to_i, 1 ].max

    scope = Genome.where.not(cgview_json_path: [ nil, "" ]).order(:accession_number)
    scope = scope.where(status: ENV["STATUS"]) if ENV["STATUS"].present? && ENV["STATUS"] != "all"
    scope = scope.where(accession_number: ENV["ACCESSION"].split(",").map(&:strip)) if ENV["ACCESSION"].present?
    genomes = scope.to_a
    genomes = genomes.first(ENV["LIMIT"].to_i) if ENV["LIMIT"].present?

    total = genomes.size
    if total.zero?
      puts "No stored maps match."
      next
    end

    puts "Tidying #{total} map(s)#{dry_run ? ' (dry run)' : ''}#{parallel > 1 ? ", #{parallel} at a time" : ''}"
    if dry_run
      genomes.each_with_index do |genome, i|
        puts "[#{i + 1}/#{total}] #{genome.accession_number} (#{genome.status}): #{genome.cgview_json_path}" \
             "#{File.exist?(genome.cgview_json_path) ? '' : ' (missing)'}"
      end
      puts "Re-run without DRY_RUN=1 to apply."
      next
    end

    queue = Queue.new
    genomes.each_with_index { |genome, index| queue << [ genome, index ] }
    lock = Mutex.new
    outcomes = Hash.new { |h, k| h[k] = [] }

    workers = Array.new([ parallel, total ].min) do
      Thread.new do
        loop do
          genome, index = queue.pop(true)
          prefix = "[#{index + 1}/#{total}] #{genome.accession_number}"
          begin
            result = BioServiceClient.post(
              "/process/tidy-map",
              { job_id: "tidy-map-#{SecureRandom.hex(6)}", accession: genome.accession_number,
                cgview_json_path: BioServiceClient.portable_path(genome.cgview_json_path) },
              url: BioServiceClient.pipeline_url
            )
            lock.synchronize do
              if result["success"] && result["changed"]
                changes = []
                if result["plots_removed"].to_i + result["tracks_removed"].to_i > 0
                  changes << "GC skew plots -#{result['plots_removed']}, tracks -#{result['tracks_removed']}"
                end
                if result["features_relabelled"].to_i > 0
                  changes << "#{result['features_relabelled']} protein-coding features renamed by strand"
                end
                changes << "#{result['legend_recoloured']} legend colours" if result["legend_recoloured"].to_i > 0
                puts "#{prefix}: tidied (#{changes.presence&.join('; ') || 'legend order'})"
                outcomes[:tidied] << genome.accession_number
              elsif result["success"]
                outcomes[:unchanged] << genome.accession_number
              elsif result["missing"]
                warn "#{prefix}: no map file at #{genome.cgview_json_path}"
                outcomes[:missing] << genome.accession_number
              else
                warn "#{prefix}: FAILED: #{result['error'].presence || 'unknown error'}"
                outcomes[:failed] << genome.accession_number
              end
            end
          rescue StandardError => e
            lock.synchronize do
              warn "#{prefix}: FAILED: #{e.class}: #{e.message}"
              outcomes[:failed] << genome.accession_number
            end
          end
        rescue ThreadError
          break
        end
      end
    end
    workers.each(&:join)

    puts "---"
    puts "Maps: tidied=#{outcomes[:tidied].size}, already tidy=#{outcomes[:unchanged].size}, " \
         "missing=#{outcomes[:missing].size}, failed=#{outcomes[:failed].size}, total=#{total}"
    abort("Failed: #{outcomes[:failed].join(', ')}") if outcomes[:failed].any?
  end
end

# Bucket stored Gene rows for a genome into the five count columns used on the
# Genome row. Mirrors the logic in bioservice/pipelines/reference_genome.run so
# the pure-DB backfill agrees with freshly-built genomes.
def gene_counts_for(genome)
  scope = Gene.where(genome_id: genome.id)
  total = scope.count

  pc = scope.where("UPPER(gene_type) = ?", "PROTEIN_CODING").count
  pseudo = scope.where("UPPER(gene_type) IN (?)", %w[PSEUDOGENE PSEUDOGENES]).count
  nc = scope.where(
    "UPPER(gene_type) IN (?)",
    %w[NON_CODING NCRNA TRNA RRNA MIRNA SNRNA SNORNA SCRNA MISC_RNA LNCRNA ANTISENSE_RNA]
  ).count
  other = [ total - pc - pseudo - nc, 0 ].max

  { genes: total, protein_coding: pc, non_coding: nc, pseudogene: pseudo, other_genes: other }
end

# Fetch NCBI's authoritative annotation gene counts for an accession via the
# bioservice (GET /accession/:acc/summary → annotation_info.stats.gene_counts),
# mapped onto the Genome count columns. These are the numbers displayed above
# the map: they include pseudogenes and non-coding genes that never become Gene
# rows (dropped on ingest for lacking a product summary), so they can't be
# derived from the genes table. Returns the counts hash, or nil when NCBI has no
# annotation stats for the accession or is unreachable. `other` -> other_genes.
def ncbi_gene_counts_for(accession)
  resp   = BioServiceClient.get("/accession/#{accession}/summary")
  report = Array(resp["reports"]).first
  return nil unless report

  gc = (((report["annotation_info"] || {})["stats"]) || {})["gene_counts"]
  return nil if gc.blank? || gc["total"].nil?

  {
    genes:          gc["total"].to_i,
    protein_coding: gc["protein_coding"].to_i,
    non_coding:     gc["non_coding"].to_i,
    pseudogene:     gc["pseudogene"].to_i,
    other_genes:    gc["other"].to_i
  }
rescue BioServiceClient::Error => e
  warn "  [#{accession}] NCBI gene-count lookup failed: #{e.class}: #{e.message}"
  nil
end

# True if any of the five gene-count columns on `genome` differs from `desired`.
# Reads `genes` via read_attribute (the plain accessor is the has_many).
def gene_counts_changed?(genome, desired)
  current = {
    genes:          genome.read_attribute(:genes),
    protein_coding: genome[:protein_coding],
    non_coding:     genome[:non_coding],
    pseudogene:     genome[:pseudogene],
    other_genes:    genome[:other_genes]
  }
  %i[genes protein_coding non_coding pseudogene other_genes]
    .any? { |k| current[k] != desired[k] }
end

# Recompute the five gene-count columns on the Genome row from its stored Gene
# rows and persist them in one save. Returns the counts hash. Shared by
# `update_genes` and `repair_missing_data` so the pure-DB backfill stays in one
# place. NOTE: this undercounts pseudogenes / non-coding genes (they're not
# persisted as Gene rows); prefer `ncbi_gene_counts_for` when NCBI is reachable.
# `genes` is written via apply_columns! because `Genome#genes=` is shadowed by
# the has_many :genes association setter.
def apply_gene_counts!(genome)
  counts = gene_counts_for(genome)
  apply_columns!(genome, {
    genes:          counts[:genes],
    protein_coding: counts[:protein_coding],
    non_coding:     counts[:non_coding],
    pseudogene:     counts[:pseudogene],
    other_genes:    counts[:other_genes]
  })
  counts
end

# Sketch (or keep) one Genome's matching signatures via the bioservice, beside
# its reference FASTA, and persist both paths onto the row. Shared by
# `build_sourmash_signatures` and `repair_missing_data`. Returns { ok:, error: }.
def build_sourmash_signature!(genome, force: false)
  result = BioServiceClient.post(
    "/process/sourmash-signature",
    {
      job_id:               "sourmash-#{SecureRandom.hex(4)}",
      accession:            genome.accession_number,
      reference_fasta_path: BioServiceClient.portable_path(genome.reference_fasta_path),
      paired_accession:     genome.paired_accession,
      force:                force
    },
    url: BioServiceClient.pipeline_url
  )
  paths = { sourmash_signature_path: result["signature_path"],
            proteome_signature_path: result["proteome_signature_path"] }.compact
  genome.update!(paths) if paths.any?
  result["success"] ? { ok: true } : { ok: false, error: result["error"] }
rescue BioServiceClient::Error => e
  { ok: false, error: "#{e.class}: #{e.message}" }
end

# The three persistent files required by a completed reference genome. Keeping
# this list in one place makes the selection, validation and DB update agree.
REFERENCE_ARTIFACT_COLUMNS = %i[
  cgview_json_path
  similarity_tsv_path
  sourmash_signature_path
].freeze

# Return the artifact column names whose stored path is blank or does not point
# to a file visible to Rails. This intentionally mirrors Genome#pipeline_complete?
# while ignoring chromosome/gene rows and status (the task scopes those itself).
def missing_reference_artifacts(genome)
  REFERENCE_ARTIFACT_COLUMNS.reject do |column|
    path = genome[column]
    path.present? && File.file?(path.to_s)
  end
end

# Ask the stateless bioservice to build only the three persistent reference
# artifacts, then atomically store their paths on the existing Genome row.
#
# Crucially, this does not create a Job and never calls PipelineResultPersister
# or PipelineArtifactIngester, so it cannot insert/update chromosome or gene
# records. The bioservice resolves its output directory from the production
# shared .env (GENOMES_DIR/DATA_DIR). No path is persisted unless all three
# returned files are visible on the shared filesystem.
def build_reference_artifacts!(genome)
  payload = {
    job_id: "artifact-backfill-#{SecureRandom.hex(6)}",
    accession: genome.accession_number,
    artifacts_only: true
  }
  payload[:paired_accession] = genome.paired_accession if genome.paired_accession.present?

  result = BioServiceClient.post("/process/reference-genome", payload, url: BioServiceClient.pipeline_url)
  unless result["success"]
    raise "bioservice failed: #{result['error'].presence || 'unknown error'}"
  end

  artifact_payload = result["artifacts"] || {}
  genome_payload = result["genome"] || {}
  paths = REFERENCE_ARTIFACT_COLUMNS.to_h do |column|
    key = column.to_s
    [ column, artifact_payload[key].presence || genome_payload[key].presence ]
  end

  missing = paths.filter_map do |column, path|
    column unless path.present? && File.file?(path.to_s)
  end
  if missing.any?
    raise "bioservice did not produce readable #{missing.join(', ')}"
  end

  # One UPDATE after validation keeps a failed build from leaving a partially
  # updated Genome row. No other Genome columns or associations are touched.
  ActiveRecord::Base.connection_pool.with_connection { genome.update!(paths) }
  paths
end

# Run independent per-genome artifact builds concurrently. The expensive
# MMseqs2 section is separately guarded inside the bioservice, so PARALLEL > 1
# overlaps NCBI downloads and network enrichment without launching an
# unbounded number of all-core similarity searches. Each worker receives its
# own Genome object and only checks out a database connection for the final,
# short path update in build_reference_artifacts!.
def build_reference_artifacts_concurrently(genomes, parallel:)
  queue = Queue.new
  genomes.each_with_index { |genome, index| queue << [ index, genome ] }
  output_lock = Mutex.new
  worker_count = [ parallel, genomes.size ].min

  workers = Array.new(worker_count) do
    Thread.new do
      outcomes = []

      loop do
        index, genome = queue.pop(true)
        prefix = "[#{index + 1}/#{genomes.size}] #{genome.accession_number}"
        started_at = Process.clock_gettime(Process::CLOCK_MONOTONIC)

        begin
          paths = build_reference_artifacts!(genome)
          elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started_at
          output_lock.synchronize do
            puts "#{prefix}: built in #{format_elapsed(elapsed)}"
            paths.each { |column, path| puts "  #{column}: #{path}" }
          end
          outcomes << :built
        rescue StandardError => e
          elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started_at
          output_lock.synchronize do
            warn "#{prefix}: FAILED after #{format_elapsed(elapsed)}: #{e.class}: #{e.message}"
          end
          outcomes << :failed
        end
      rescue ThreadError
        break
      end

      outcomes
    end
  end

  workers.flat_map(&:value)
end

def format_elapsed(seconds)
  total = seconds.round
  hours, remainder = total.divmod(3600)
  minutes, secs = remainder.divmod(60)
  hours.positive? ? format("%dh %02dm %02ds", hours, minutes, secs) : format("%dm %02ds", minutes, secs)
end

# "45.2%", or "-" when there is nothing to divide by.
def annotation_audit_share(count, total)
  total.to_i.positive? ? format("%.1f%%", 100.0 * count.to_i / total) : "-"
end

# Collection totals for genomes:annotation_audit, from GenomeAnnotationAudit
# rows. Returns the lines to print.
def annotation_audit_summary(rows)
  # UniProt coverage bands genomes are counted into, as [floor, label].
  bands_by_floor = [
    [ 0.95, ">=95%" ], [ 0.80, "80-95%" ], [ 0.50, "50-80%" ], [ 0.20, "20-50%" ], [ 0.05, "5-20%" ], [ 0.0, "<5%" ]
  ]
  sum      = ->(column) { rows.sum { |row| row[column].to_i } }
  affected = ->(column) { rows.count { |row| row[column].to_i.positive? } }
  missing  = lambda do |column|
    rows.count { |row| row[column] == "no" || row[column] == 0 }
  end

  coding = sum.call("coding_genes")
  bands = Hash.new(0)
  rows.each do |row|
    next unless row["coding_genes"].to_i.positive?

    share = row["coding_with_uniprot"].to_f / row["coding_genes"].to_i
    bands[bands_by_floor.find { |floor, _| share >= floor }.last] += 1
  end

  [
    "=" * 70,
    "ANNOTATION AUDIT: #{rows.size} genome(s)",
    "  backfills missing:     " + {
      "chromosome rows" => missing.call("chromosome_rows"), "chromosome names" => missing.call("named_chromosomes"),
      "assembly metadata" => missing.call("assembly_metadata"), "transcripts" => missing.call("transcripts"),
      "gene loci" => missing.call("gene_loci_rows"), "annotation refresh" => missing.call("annotation_refreshed"),
      "map file" => missing.call("map_file"),
      "similarity" => missing.call("similarity_file"), "signature" => missing.call("signature_file")
    }.map { |label, count| "#{label} #{count}" }.join(" · "),
    "  duplicate rows:        #{sum.call('duplicate_rows')} in #{affected.call('duplicate_rows')} genome(s)",
    "  off-assembly rows:     #{sum.call('off_assembly_rows')} in #{affected.call('off_assembly_rows')} genome(s)",
    "  reference integrity:   #{rows.count { |r| r['reference_integrity'] == 'failed' }} failed, " \
      "#{rows.count { |r| r['reference_integrity'] == 'unknown' }} unknown (sequence manifest not recorded)",
    "  rows without a contig: #{sum.call('no_contig_rows')} in #{affected.call('no_contig_rows')} genome(s)",
    "  coding rows not on the representative transcript: #{sum.call('coding_rows_not_representative')} " \
    "(#{affected.call('coding_rows_not_representative')} genome(s)); with no representative loaded: " \
    "#{sum.call('coding_rows_no_representative')}",
    "  protein-coding genes:  #{coding}; UniProt #{annotation_audit_share(sum.call('coding_with_uniprot'), coding)}, " \
    "GO #{annotation_audit_share(sum.call('coding_with_go'), coding)}, " \
    "domains #{annotation_audit_share(sum.call('coding_with_domains'), coding)}, " \
    "Pfam #{annotation_audit_share(sum.call('coding_with_pfam'), coding)}",
    "  genomes by UniProt coverage: " +
      bands_by_floor.reverse.map { |_, label| "#{label} #{bands[label]}" }.join(" · "),
    "=" * 70
  ]
end

# Pure-read audit of a single Genome: which associated rows exist and which
# on-disk artifacts are present. Used by `repair_missing_data` to decide which
# idempotent steps to run. Reads the count columns via [] / read_attribute
# because `Genome#genes` resolves to the has_many association, not the column.
def genome_repair_status(genome)
  file_present = lambda do |attr|
    path = genome[attr]
    path.present? && File.exist?(path.to_s)
  end

  count_cols_blank = %i[protein_coding non_coding pseudogene other_genes]
                     .any? { |f| genome[f].nil? } || genome.read_attribute(:genes).nil?

  {
    has_chromosomes:    Chromosome.where(genome_id: genome.id).exists?,
    has_genes:          Gene.where(genome_id: genome.id).exists?,
    cgview_present:     file_present.call(:cgview_json_path),
    similarity_present: file_present.call(:similarity_tsv_path),
    sourmash_present:   file_present.call(:sourmash_signature_path),
    busco_blank:        genome.busco_score.blank?,
    gene_counts_blank:  count_cols_blank
  }
end

# Adopt NCBI's current accession for a Genome that has been superseded, renaming
# the row and its Chromosome/Gene children in place so existing linked data is
# preserved and no duplicate Genome row is created. Refuses (":collision") when
# another Genome row already holds `current_accession`, since accession_number
# is unique. The *_path columns are left pointing at the (still-valid) files
# under the old-accession directory. Returns :renamed, :collision, or :noop.
def rename_genome_accession!(genome, current_accession, dry_run:)
  old = genome.accession_number
  return :noop if current_accession.blank? || current_accession == old
  if Genome.where(accession_number: current_accession).where.not(id: genome.id).exists?
    return :collision
  end
  return :renamed if dry_run

  Genome.transaction do
    Chromosome.where(genome_id: genome.id)
              .update_all(genome_accession: current_accession, updated_at: Time.current)
    Gene.where(genome_id: genome.id)
        .update_all(genome_accession: current_accession, updated_at: Time.current)
    genome.update!(accession_number: current_accession)
  end
  :renamed
end

# Repair a genome that is already marked complete: verify its derived data and
# fill anything missing. Cheap fixes (gene-count columns from Gene rows, sourmash
# via its endpoint) always run; regenerating similarity/busco/cgview or missing
# chromosome/gene rows needs a full reference rebuild and only happens with
# allow_rebuild (REBUILD_SIMILARITY=1). Idempotent.
def repair_complete_genome!(genome, dry_run:, allow_rebuild:, prefix:, summary:)
  st = genome_repair_status(genome)
  actions = []

  # Gene-type counts: NCBI's annotation stats are authoritative. Counting the
  # persisted Gene rows undercounts pseudogenes / non-coding genes (they're
  # dropped on ingest for lacking a product summary), so a row-based count wrongly
  # shows 0 pseudogenes even when the CGView map has them. Only genomes whose
  # counts look suspect (blank, zero pseudogenes, or zero total) trigger an NCBI
  # lookup, so a healthy genome costs no network call. Fall back to row-bucketing
  # only when NCBI has no stats/is unreachable and the columns are blank.
  counts_suspect = st[:gene_counts_blank] ||
                   genome[:pseudogene].to_i.zero? ||
                   genome.read_attribute(:genes).to_i.zero?
  desired = nil
  source  = nil
  if counts_suspect
    desired = ncbi_gene_counts_for(genome.accession_number)
    source  = "NCBI"
    if desired.nil? && st[:gene_counts_blank] && st[:has_genes]
      desired = gene_counts_for(genome)
      source  = "Gene rows (NCBI unavailable)"
    end
  end

  if desired && gene_counts_changed?(genome, desired)
    label = "gene counts from #{source} (pc=#{desired[:protein_coding]}, nc=#{desired[:non_coding]}, " \
            "pseudo=#{desired[:pseudogene]}, other=#{desired[:other_genes]})"
    if dry_run
      actions << "would set #{label}"
    else
      apply_columns!(genome, desired.slice(:genes, :protein_coding, :non_coding, :pseudogene, :other_genes))
      actions << "set #{label}"
      summary[:gene_counts_filled] += 1
    end
  end

  unless st[:sourmash_present]
    if dry_run
      actions << "would generate missing sourmash signature"
    else
      res = build_sourmash_signature!(genome)
      if res[:ok]
        actions << "sourmash built"
        summary[:sourmash_built] += 1
      else
        actions << "sourmash FAILED: #{res[:error]}"
        summary[:sourmash_failed] += 1
      end
    end
  end

  # Anything below can only be produced by a full reference rebuild.
  heavy = []
  heavy << "chromosomes" unless st[:has_chromosomes]
  heavy << "genes"       unless st[:has_genes]
  heavy << "cgview"      unless st[:cgview_present]
  heavy << "similarity"  unless st[:similarity_present]
  heavy << "busco_score" if st[:busco_blank]

  if heavy.any?
    if !allow_rebuild
      actions << "MISSING #{heavy.join(' + ')} (needs full rebuild; re-run with REBUILD_SIMILARITY=1)"
      summary[:heavy_skipped] += 1
    elsif dry_run
      actions << "would full-rebuild to regenerate #{heavy.join(' + ')}"
    else
      outcome = add_reference_genome!(accession: genome.accession_number,
                                      paired: genome.paired_accession, force: true)
      actions << "full rebuild -> #{outcome} (for #{heavy.join(' + ')})"
      summary[:rebuilt] += 1
    end
  end

  if actions.empty?
    puts "#{prefix}: OK (complete, nothing missing)"
    summary[:complete_ok] += 1
  else
    puts "#{prefix}: #{actions.join('; ')}"
    summary[:complete_repaired] += 1
  end
end

# Repair a genome that isn't complete: confirm NCBI has it at an eligible
# assembly level (from the batch pre-filter), adopt a newer current accession in
# place when safe, then run the source-of-truth build for the missing steps.
# `add_reference_genome!` and the bioservice handle download/import/similarity/
# sourmash idempotently and dedup against existing rows, so this never
# duplicates data.
def repair_incomplete_genome!(genome, eligible:, prefiltered:, dry_run:, prefix:, summary:)
  acc = genome.accession_number

  unless eligible.key?(acc)
    puts "#{prefix}: SKIP (#{prefiltered[acc] || 'not eligible on NCBI'})"
    summary[:incomplete_skipped] += 1
    return
  end

  current = eligible[acc]
  if current.present? && current != acc
    case rename_genome_accession!(genome, current, dry_run: dry_run)
    when :collision
      puts "#{prefix}: SKIP (current accession #{current} already used by another Genome row)"
      summary[:accession_collision] += 1
      return
    when :renamed
      puts "#{prefix}: accession updated #{acc} -> #{current}#{dry_run ? ' (dry-run)' : ''}"
      summary[:accession_updated] += 1
    end
  end

  # In a real run the row was renamed above; in dry-run it wasn't, so report
  # against the accession we'd build under.
  build_acc = dry_run && current.present? ? current : genome.accession_number

  if dry_run
    st = genome_repair_status(genome)
    missing = []
    missing << "chromosomes" unless st[:has_chromosomes]
    missing << "genes"       unless st[:has_genes]
    missing << "cgview"      unless st[:cgview_present]
    missing << "similarity"  unless st[:similarity_present]
    missing << "sourmash"    unless st[:sourmash_present]
    puts "#{prefix}: would build #{build_acc} (missing: #{missing.empty? ? 'status only' : missing.join(', ')})"
    summary[:incomplete_would_build] += 1
    return
  end

  case add_reference_genome!(accession: build_acc, paired: genome.paired_accession)
  when :built
    puts "#{prefix}: built"
    summary[:incomplete_built] += 1
  when :enqueued
    puts "#{prefix}: enqueued (genome_processing_bulk)"
    summary[:incomplete_enqueued] += 1
  when :skipped
    puts "#{prefix}: skipped by build (already complete or refused)"
    summary[:incomplete_skipped] += 1
  end
end

# Write a hash of column => value onto an ActiveRecord record, bypassing
# setters that may be shadowed by association accessors (e.g. `Genome#genes=`
# is overridden by `has_many :genes` and expects an iterable). Saves in one
# go. Silently ignores keys that aren't actual columns.
def apply_columns!(record, attrs)
  cols = record.class.column_names
  attrs.each do |k, v|
    next unless cols.include?(k.to_s)
    record.write_attribute(k, v)
  end
  record.save!
end

# Derive the directory-name taxonomy group for a Genome row.
# Mirrors services/FileStorage.resolve_taxonomy_group on the bioservice side.
def taxonomy_group_for(genome)
  k = genome.kingdom.to_s.downcase
  p = genome.phylum.to_s.downcase
  c = genome.class_name.to_s.downcase
  o = genome.order_name.to_s.downcase

  return "fungi"                if k == "fungi"
  return "plants"               if k == "viridiplantae"
  return "insects"              if c == "insecta"
  return "bird"                 if c == "aves"
  return "primates"             if o == "primates"
  return "rodents"              if o == "rodentia"
  return "cetartiodactyla"      if %w[artiodactyla cetartiodactyla].include?(o)
  return "other_mammals"        if c == "mammalia"
  return "fish"                 if %w[actinopterygii chondrichthyes sarcopterygii].include?(c)
  return "other_vertebrates"    if p == "chordata"
  return "other_invertebrates"  if k == "metazoa"
  "other"
end

# Only Chromosome / Complete Genome assemblies are worth building — anything
# below is refused by the bioservice gate anyway. Kept in sync with
# reference_genome.ELIGIBLE_ASSEMBLY_LEVELS on the Python side.
PREFILTER_ELIGIBLE_LEVELS = [ "Chromosome", "Complete Genome" ].freeze

# Batch-fetch NCBI assembly metadata for `accessions` in ONE bioservice call
# (POST /genomes/summary-batch) and partition them before any Job row, download,
# or per-accession bioservice round trip is created. Replaces N assembly-level
# gate calls (one per accession, deep inside each build) with a single summary
# request, as the NCBI datasets docs recommend for bulk ingestion.
#
# Returns [eligible, skipped]:
#   eligible => { input_accession => accession_to_build }  (maps a superseded
#               accession onto NCBI's current one so the build uses the live id)
#   skipped  => { input_accession => human-readable reason }
# Duplicates collapse (the caller also guards, but callers may pass dupes).
#
# Fail-open: if the bioservice / NCBI is unreachable, every accession is treated
# as eligible (mapped to itself) so a transient outage degrades to the previous
# per-accession behaviour (the pipeline still gates assembly level) rather than
# refusing the whole run.
def prefilter_accessions(accessions)
  uniq = accessions.map { |a| a.to_s.strip }.reject(&:empty?).uniq
  eligible = {}
  skipped  = {}
  return [ eligible, skipped ] if uniq.empty?

  puts "Pre-filtering #{uniq.size} accession(s) via one NCBI batch summary..."
  begin
    resp = BioServiceClient.post("/genomes/summary-batch", { accessions: uniq }, timeout: 180)
  rescue BioServiceClient::Error => e
    warn "  [prefilter] batch summary failed (#{e.class}: #{e.message}); " \
         "building all #{uniq.size} accession(s) without pre-filter"
    uniq.each { |a| eligible[a] = a }
    return [ eligible, skipped ]
  end

  by_input = Array(resp["items"]).index_by { |it| it["input_accession"] }

  uniq.each do |acc|
    item = by_input[acc]
    if item.nil? || !item["found"]
      skipped[acc] = "not found on NCBI"
      next
    end

    level = item["assembly_level"].to_s
    unless PREFILTER_ELIGIBLE_LEVELS.include?(level)
      skipped[acc] = "assembly level #{level.inspect} is not Chromosome/Complete Genome"
      next
    end

    # Build under NCBI's current accession when the input has been superseded.
    current = item["current_accession"].to_s.strip
    eligible[acc] = current.empty? ? acc : current
  end

  [ eligible, skipped ]
end

# Shared helper used by add_reference, add_yeast, ref_annotations.
# Placed at top-level for rake-task reuse (can't use Ruby methods inside namespaces as-is).
#
# Synchronous by default: creates the Job row, POSTs to the bioservice, blocks
# until the build finishes, persists the result, and marks the Job row. This is
# the "run it like a script" path — you watch it finish and it raises (non-zero
# exit) on failure, which is what you want for a manual CLI add or CI.
#
# Pass ASYNC=1 to instead hand the build off to `ReferenceGenomeJob` on the
# lower-priority `genome_processing_bulk` Sidekiq queue and return immediately.
# Because that queue sits *below* `genome_processing` in Sidekiq's strict
# ordering, interactive user submissions are always picked up before
# admin/rake-triggered builds. Monitor async builds via the Job rows
# (`Job.active`) or the app's jobs UI. Useful for bulk runs you don't want
# tying up your terminal.
#
# Idempotency: returns :skipped (without building, enqueuing, or contacting the
# bioservice) when one already exists for this accession AND
# `Genome#pipeline_complete?` reports DB rows + on-disk artifacts are all in
# place. Pass FORCE=1 to rebuild anyway. This makes
# `rake genomes:ref_annotations CSV=...` resumable across the inevitable
# bioservice outage / NCBI rate-limit / 14-hour vertebrate run.
#
# Returns a Symbol describing the outcome (:skipped, :built, :enqueued) so the
# bulk ref_annotations task can tally results without re-deriving them.
# Builds (or with ASYNC=1 enqueues) each [accession, paired] pair through
# add_reference_genome!, printing one tagged line per outcome, and returns the
# tally. A blocking run keeps PARALLEL builds (default 4) in flight: each is one
# request to the pipeline host, which serializes its MMseqs2 step itself
# (MMSEQS_MAX_CONCURRENT), so the others overlap their downloads and FASTA
# writing with it. Enqueued builds run SIDEKIQ_BULK_CONCURRENCY at a time.
def build_reference_genomes!(builds, async: ENV["ASYNC"].to_s == "1",
                             parallel: [ ENV.fetch("PARALLEL", "4").to_i, 1 ].max)
  tally = Hash.new(0)
  build_one = lambda do |accession, paired|
    add_reference_genome!(accession: accession, paired: paired, async: async)
  rescue => e
    warn "  [#{accession}] FAILED: #{e.class}: #{e.message}"
    :failed
  end

  workers = async ? 1 : [ parallel, builds.size ].min
  if workers <= 1
    builds.each { |accession, paired| tally[build_one.call(accession, paired)] += 1 }
    return tally
  end

  # Each build holds a connection while it saves its genes, and its progress
  # monitor polls on another.
  DatabasePool.ensure_at_least!(workers * 2 + 1)
  puts "Building #{builds.size} genome(s), #{workers} at a time"
  queue = Queue.new
  builds.each { |build| queue << build }
  queue.close
  lock = Mutex.new
  Array.new(workers) do
    Thread.new do
      while (build = queue.pop)
        outcome = build_one.call(*build)
        lock.synchronize { tally[outcome] += 1 }
      end
    end
  end.each(&:join)
  tally
end

def report_reference_builds(tally, prefiltered)
  puts "---"
  puts "Total: #{tally.values.sum}, enqueued: #{tally[:enqueued]}, built: #{tally[:built]}, " \
       "skipped: #{tally[:skipped]}, pre-filtered: #{prefiltered.size}, failed: #{tally[:failed]}"
  return unless tally[:enqueued].positive?

  puts "Builds are running in Sidekiq (queue=genome_processing_bulk, " \
       "#{ENV.fetch('SIDEKIQ_BULK_CONCURRENCY', 4)} at a time). Monitor with `Job.active` or the jobs UI."
end

def add_reference_genome!(accession:, paired: nil,
                          force: ENV["FORCE"].to_s == "1",
                          async: ENV["ASYNC"].to_s == "1")
  existing = Genome.find_by(accession_number: accession)
  if existing&.pipeline_complete? && !force
    puts "  [#{accession}] skipped (already complete; pass FORCE=1 to rebuild)"
    return :skipped
  end
  if existing&.status == GenomeSuppression::STATUS && !force
    puts "  [#{accession}] skipped (retired: #{existing.message}; pass FORCE=1 to rebuild)"
    return :skipped
  end

  job = Job.create!(
    job_type:            :reference,
    status:              :queued,
    reference_accession: accession,
    current_step:        "queued from rake"
  )

  if async
    ReferenceGenomeJob.set(queue: "genome_processing_bulk").perform_async(job.job_id, paired)
    puts "  [#{accession}] enqueued (job_id=#{job.job_id}, queue=genome_processing_bulk)"
    :enqueued
  else
    # run_reference_build_inline! returns :skipped on a deliberate refusal
    # (e.g. assembly level not eligible), otherwise the built Genome.
    run_reference_build_inline!(job, accession, paired) == :skipped ? :skipped : :built
  end
end

# Inline (synchronous) reference build — POSTs to the bioservice, blocks for the
# whole run, persists the result, and marks the Job row. This is the default
# rake path; the ASYNC=1 path runs the equivalent logic inside
# ReferenceGenomeJob. Raises on failure so a sync run exits non-zero.
def run_reference_build_inline!(job, accession, paired)
  payload = { job_id: job.job_id, accession: accession }
  payload[:paired_accession] = paired if paired.present?

  puts "  -> POST /process/reference-genome (#{accession})"
  puts "     [#{accession}] job_id=#{job.job_id}"

  # The POST below blocks for the whole (potentially multi-hour) build. The
  # bioservice reports fine-grained progress back to *this* Job row via the
  # Rails internal API, so tail it on a background thread and echo transitions
  # to the terminal — otherwise the run looks frozen until it returns.
  monitor = start_job_progress_monitor(job)

  result = BioServiceClient.post("/process/reference-genome", payload, url: BioServiceClient.pipeline_url)

  stop_job_progress_monitor(monitor)

  if result["skipped"]
    # Deliberate refusal (e.g. assembly level not eligible), not a failure.
    # Mark any existing genome row so the bulk task won't keep retrying it.
    Genome.where(accession_number: accession)
          .update_all(status: "ineligible", message: result["error"], updated_at: Time.current)
    job.update!(status: :cancelled, current_step: "Skipped",
                error_message: result["error"].to_s.truncate(1000), completed_at: Time.current)
    puts "  [#{accession}] skipped (#{result['error']})"
    :skipped
  elsif result["success"]
    puts "     [#{Time.current.strftime('%H:%M:%S')}] [#{accession}] persisting genome, chromosomes and genes to DB..."
    genome = PipelineResultPersister.new(result).persist!
    job.update!(
      status:           :completed,
      progress:         100,
      current_step:     "Complete",
      result_accession: result["accession"],
      completed_at:     Time.current
    )
    if genome&.id
      RegulatoryEnrichmentJob.perform_async(genome.id)
      GenomeOtherNamesJob.perform_async(genome.id)
      puts "     [#{accession}] queued regulatory enrichment and other names (genome_id=#{genome.id})"
    end
    puts "  [#{accession}] built ok"
    genome
  else
    job.update!(
      status:        :failed,
      error_message: result["error"].to_s.truncate(1000),
      completed_at:  Time.current
    )
    raise "bioservice reported failure: #{result['error']}"
  end
rescue BioServiceClient::Error => e
  job&.update!(status: :failed, error_message: e.message, completed_at: Time.current)
  raise
ensure
  stop_job_progress_monitor(monitor)
end

# Tail a Job row on a background thread while a blocking bioservice call runs,
# printing each progress/current_step transition to the terminal. The bio
# pipeline PATCHes its progress onto this same row (see
# bioservice/clients/rails_client.update_progress), so the rake process only
# has to poll. Returns the Thread (or nil) — pass it to
# `stop_job_progress_monitor` in an ensure block.
#
# Each poll checks out its own connection via `with_connection` (and releases
# it immediately) so the monitor never holds the main thread's connection, and
# every error is swallowed: a transient DB blip must not kill the build.
def start_job_progress_monitor(job, interval: 3)
  return nil unless job&.job_id

  started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
  Thread.new do
    last = nil
    loop do
      sleep interval
      begin
        row = ActiveRecord::Base.connection_pool.with_connection do
          Job.where(job_id: job.job_id).pick(:progress, :current_step, :status)
        end
        next unless row

        progress, current_step, _status = row
        key = [ progress, current_step ]
        next if key == last

        last = key
        elapsed = (Process.clock_gettime(Process::CLOCK_MONOTONIC) - started).round
        mins, secs = elapsed.divmod(60)
        pct = progress.nil? ? "--" : "#{progress}%"
        puts "     [#{Time.current.strftime('%H:%M:%S')}] [#{job.reference_accession}] #{pct.ljust(4)} " \
             "#{current_step} (elapsed #{mins}m#{secs.to_s.rjust(2, '0')}s)"
      rescue StandardError => e
        Rails.logger.debug("progress monitor poll failed: #{e.class}: #{e.message}")
      end
    end
  end
end

# Stop a monitor thread started by `start_job_progress_monitor`. Safe to call
# with nil or more than once.
def stop_job_progress_monitor(thread)
  return unless thread&.alive?
  thread.kill
  thread.join(1)
rescue StandardError
  nil
end

# Run the bioservice gene-record pass for one genome and ingest what it wrote:
# genes first, keyed per locus, so the transcripts that follow link to the new
# rows; then the provenance on the genome row.
#
# Synthetic job_id with `report_progress: false`, as for every rake-driven
# pass: there is no Job row to PATCH. The persisted contig list is passed so
# loci on unplaced scaffolds, alt loci and patches are skipped.
#
# Returns [GeneRecordIngester::Result, TranscriptArtifactIngester::Result,
# the bioservice result].
def load_gene_records!(genome, rewrite_cgview: true)
  contigs = genome.chromosomes.pluck(:chr_accession).compact
  raise "genome has no persisted chromosomes" if contigs.empty?

  result = BioServiceClient.post(
    "/process/gene-records",
    {
      job_id: "gene-records-#{SecureRandom.hex(6)}",
      accession: genome.accession_number,
      chromosome_accessions: contigs,
      organism_id: genome.organism_id,
      report_progress: false,
      rewrite_cgview: rewrite_cgview
    },
    url: BioServiceClient.pipeline_url
  )
  raise "bioservice failed: #{result['error'].presence || 'unknown error'}" unless result["success"]

  genes_path = result["genes_jsonl"]
  transcripts_path = result["transcripts_jsonl"]
  [ genes_path, transcripts_path ].each do |path|
    raise "bioservice reported success but produced no #{File.basename(path.to_s)}" if path.blank?
    raise "#{path} is not readable" unless File.file?(path)
  end

  stats = result["stats"] || {}
  genes = GeneRecordIngester.new(genome, genes_path).ingest!
  transcripts = TranscriptArtifactIngester.new(genome, transcripts_path).ingest!

  sources = {
    "stats" => stats,
    "sources" => result["sources"] || {},
    "ingest" => genes.to_h.transform_keys(&:to_s)
  }
  # A bioservice that kept the gene reports' link-outs says so; genomes:gene_xrefs
  # then has nothing to add to this genome.
  if result.dig("sources", "report_xrefs")
    sources["gene_xrefs"] = { "at" => Time.current.iso8601, "via" => "gene-records" }
  end
  genome.update_columns(
    annotation_refreshed_at: Time.current,
    annotation_sources: sources,
    cgview_json_path: result.dig("cgview", "cgview_json_path").presence || genome.cgview_json_path
  )
  [ genes, transcripts, result ]
end

# Fetch one genome's gene-report link-outs from the bioservice and merge them
# into its gene rows (genomes:gene_xrefs). Returns [GeneXrefMerger::Result,
# the bioservice's stats].
def load_gene_xrefs!(genome)
  gene_ids = genome.genes.where.not(gene_id: nil).distinct.pluck(:gene_id)
  raise "genome has no gene rows with a GeneID" if gene_ids.empty?

  result = BioServiceClient.post(
    "/process/gene-xrefs",
    { job_id: "gene-xrefs-#{SecureRandom.hex(6)}", accession: genome.accession_number, gene_ids: gene_ids.map(&:to_s) },
    url: BioServiceClient.pipeline_url
  )
  raise "bioservice failed: #{result['error'].presence || 'unknown error'}" unless result["success"]

  merged = GeneXrefMerger.new(genome, result["xrefs"]).merge!
  stats = result["stats"] || {}
  genome.update_columns(
    annotation_sources: (genome.annotation_sources || {}).merge(
      "gene_xrefs" => { "at" => Time.current.iso8601, "via" => "gene-xrefs", "stats" => stats }.merge(merged.to_h)
    )
  )
  [ merged, stats ]
end

# genomes:gene_xrefs over a batch of [genome, index] pairs, `parallel` at a
# time; the wait is NCBI's. Returns { accession => :done | :failed }.
def gene_xrefs_concurrently(batch, total:, parallel:)
  queue = Queue.new
  batch.each { |pair| queue << pair }
  output_lock = Mutex.new
  outcomes = {}

  workers = Array.new([ parallel, batch.size ].min) do
    Thread.new do
      loop do
        genome, index = queue.pop(true)
        prefix = "[#{index + 1}/#{total}] #{genome.accession_number}"
        started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
        begin
          merged, stats = ActiveRecord::Base.connection_pool.with_connection { load_gene_xrefs!(genome) }
          elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
          output_lock.synchronize do
            authorities = (stats["authorities"] || {}).map { |name, count| "#{name} #{count}" }.join(", ")
            puts "#{prefix}: #{merged.genes_with_xrefs} of #{stats['requested']} GeneIDs have links, " \
                 "#{merged.rows_updated} rows updated in #{format_elapsed(elapsed)} " \
                 "(Ensembl #{stats['ensembl'].to_i}, NCBI Ortholog #{stats['ncbi_ortholog'].to_i}" \
                 "#{authorities.present? ? ", #{authorities}" : ''})"
            outcomes[genome.accession_number] = :done
          end
        rescue StandardError => e
          elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
          output_lock.synchronize do
            warn "#{prefix}: FAILED after #{format_elapsed(elapsed)}: #{e.class}: #{e.message}"
            outcomes[genome.accession_number] = :failed
          end
        end
      rescue ThreadError
        break
      end
    end
  end
  workers.each(&:join)
  outcomes
end

# Run the gene-record pass for a batch of [genome, index] pairs, `parallel` at a
# time. The bioservice call is where the time goes (EBI's streams), and each
# worker holds its own database connection only for its genome's ingest.
# Returns { accession => :refreshed | :failed }.
def refresh_gene_records_concurrently(batch, total:, parallel:, keep_map:)
  queue = Queue.new
  batch.each { |pair| queue << pair }
  output_lock = Mutex.new
  outcomes = {}

  workers = Array.new([ parallel, batch.size ].min) do
    Thread.new do
      loop do
        genome, index = queue.pop(true)
        prefix = "[#{index + 1}/#{total}] #{genome.accession_number}"
        started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
        begin
          genes, transcripts, result = ActiveRecord::Base.connection_pool.with_connection do
            load_gene_records!(genome, rewrite_cgview: !keep_map)
          end
          elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
          output_lock.synchronize do
            puts "#{prefix}: #{genes.upserted} rows (#{genes.inserted} new, #{genes.retired} retired), " \
                 "#{transcripts.inserted} transcripts in #{format_elapsed(elapsed)}"
            gene_record_notes(result).each { |line| puts "  #{line}" }
            if genes.skipped_duplicate_locus.positive?
              puts "  #{genes.skipped_duplicate_locus} later record(s) for a locus already in the file skipped"
            end
            outcomes[genome.accession_number] = :refreshed
          end
        rescue StandardError => e
          elapsed = Process.clock_gettime(Process::CLOCK_MONOTONIC) - started
          output_lock.synchronize do
            warn "#{prefix}: FAILED after #{format_elapsed(elapsed)}: #{e.class}: #{e.message}"
            outcomes[genome.accession_number] = :failed
          end
        end
      rescue ThreadError
        break
      end
    end
  end
  workers.each(&:join)
  outcomes
end

# What is worth printing about one genome's gene-record pass: coverage, GFF3
# anomalies, and what the map rewrite changed.
def gene_record_notes(result)
  stats = result["stats"] || {}
  notes = [ gene_record_coverage_line(stats) ]
  anomalies = stats.slice("malformed_lines", "orphan_transcripts", "orphan_parts").reject { |_, v| v.to_i.zero? }
  notes << "GFF3 anomalies: #{anomalies.to_json}" if anomalies.any?
  if (cgview = result["cgview"]).present?
    notes << "map: #{cgview['features_before']} -> #{cgview['features_after']} features (#{cgview['by_family'].to_json})"
  end
  notes
end

# "UniProt 97.5% (18853 reviewed) · InterPro 97.5% · GO 95.9% of 19898 coding
# genes", from the gene-record pass's stats; the genome page shows the same.
def gene_record_coverage_line(stats)
  AnnotationCoverage.new(stats).line
end

# Run the bioservice gene-structure pass for one genome and ingest the result.
#
# Uses a synthetic job_id with `report_progress: false`, matching
# `build_reference_artifacts!`: rake-driven maintenance has no Job row, so the
# bioservice must not PATCH progress for an id that doesn't exist.
#
# The persisted contig list is passed explicitly so the parser drops features on
# unplaced scaffolds / alt loci / patches, the reason a human build doesn't end
# up with transcripts pointing at contigs the viewer has never heard of.
def load_gene_structures!(genome)
  contigs = genome.chromosomes.pluck(:chr_accession).compact
  raise "genome has no persisted chromosomes" if contigs.empty?

  result = BioServiceClient.post(
    "/process/gene-structures",
    {
      job_id: "gene-structures-#{SecureRandom.hex(6)}",
      accession: genome.accession_number,
      chromosome_accessions: contigs,
      report_progress: false
    },
    url: BioServiceClient.pipeline_url
  )

  unless result["success"]
    raise "bioservice failed: #{result['error'].presence || 'unknown error'}"
  end

  path = result["transcripts_jsonl"]
  raise "bioservice reported success but produced no transcripts.jsonl" if path.blank?
  raise "transcripts.jsonl is not readable at #{path}" unless File.file?(path)

  stats = result["stats"] || {}
  # Only genuine anomalies are worth surfacing. `non_genic_rows` is expected and
  # large (RefSeq functional elements: ~290k on human), so it is not an anomaly.
  anomalies = stats.slice("malformed_lines", "orphan_transcripts", "orphan_parts")
                   .reject { |_, v| v.to_i.zero? }
  puts "  GFF3 anomalies: #{anomalies.to_json}" if anomalies.any?
  if stats["unknown_seqid_count"].to_i.positive?
    puts "  #{stats['unknown_seqid_count']} GFF3 seqid(s) not in the contig list (skipped)"
  end

  TranscriptArtifactIngester.new(genome, path).ingest!
end
