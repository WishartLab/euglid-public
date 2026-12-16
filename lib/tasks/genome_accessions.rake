# Applies the accession-refresh plan produced by
# `bioservice/scripts/update_reference_accessions.py`.
#
# The Python side talks to NCBI and decides *what* should change; it never
# writes to PostgreSQL (bioservice ships no Postgres driver on purpose). This
# task is the write half, so every mutation still goes through ActiveRecord.
#
#   conda run -n euglid python bioservice/scripts/update_reference_accessions.py \
#     --from-db --out tmp/accession_plan.json --tsv tmp/accession_plan.tsv
#   bin/rails 'genomes:apply_accession_plan[tmp/accession_plan.json]'          # dry run
#   APPLY=1 bin/rails 'genomes:apply_accession_plan[tmp/accession_plan.json]'  # write
#
# Dry run is the default: this rewrites the primary identifier of reference
# genomes and invalidates everything derived from them.
#
# Applying only renames the row. Everything built from the old assembly — the
# chromosome/gene/transcript rows and the files under its accession — is still
# there, and a plain re-annotation would merge into it rather than replace it
# (the ingester is additive). `rebuild_accession_plan` is the follow-up that
# purges what belongs to the retired accession and rebuilds each genome in
# place, one at a time: the reference build (chromosomes, genes, the reference
# FASTA, cgview/similarity/sourmash), then the gene-structure load for genomes
# that had one. It is meant for a long `screen` session and re-running it
# resumes — every step skips what is already done.
#
#   bin/rails 'genomes:rebuild_accession_plan[tmp/accession_plan.json]'          # dry run
#   APPLY=1 bin/rails 'genomes:rebuild_accession_plan[tmp/accession_plan.json]'  # purge + rebuild

require "fileutils"
require "json"

namespace :genomes do
  desc "Apply the NCBI accession-refresh plan (dry run unless APPLY=1)"
  task :apply_accession_plan, [ :plan_path ] => :environment do |_t, args|
    plan_path = args[:plan_path] or abort "usage: rake 'genomes:apply_accession_plan[plan.json]'"
    abort "plan not found: #{plan_path}" unless File.exist?(plan_path)

    apply  = ENV["APPLY"].to_s == "1"
    purge  = ENV["PURGE_ROWS"].to_s == "1"
    plan   = JSON.parse(File.read(plan_path))
    updates = plan.fetch("updates", [])

    puts "Plan generated #{plan['generated_at']} from #{plan['source']}"
    puts "  updates: #{updates.size}   review-only: #{plan.fetch('review', []).size}"
    puts apply ? "  MODE: APPLY (writing)" : "  MODE: dry run (set APPLY=1 to write)"
    puts "  PURGE_ROWS=1: chromosomes/genes/transcripts will be deleted" if purge
    puts

    # Artifacts were fetched for the *old* accession, so any accession change
    # invalidates them. Clearing the paths (rather than deleting files) is
    # reversible and lets the existing build tasks refill them.
    stale_columns = %i[
      reference_fasta_path reference_fai_path reference_fasta_md5
      cgview_json cgview_json_path similarity_tsv_path sourmash_signature_path
    ]

    changed = skipped = conflicted = missing = 0

    updates.each do |entry|
      old_acc = entry["old_accession"]
      new_acc = entry["new_accession"]
      genome  = entry["genome_id"] ? Genome.find_by(id: entry["genome_id"]) : nil
      genome ||= Genome.find_by(accession_number: old_acc)

      if genome.nil?
        puts "  MISSING  #{old_acc}: no genomes row"
        missing += 1
        next
      end

      # The plan is a snapshot. If the row moved since it was generated, leave
      # it alone rather than overwriting whatever it holds now.
      if genome.accession_number != old_acc
        puts "  SKIP     ##{genome.id}: expected #{old_acc}, found #{genome.accession_number}"
        skipped += 1
        next
      end

      # accession_number is uniquely indexed. Two suppressed rows of one
      # lineage can resolve to the same replacement; the Python side routes
      # those to `review`, and this is the belt-and-braces check.
      holder = Genome.where(accession_number: new_acc).where.not(id: genome.id).first
      if holder
        puts "  CONFLICT ##{genome.id} #{old_acc} -> #{new_acc}: held by ##{holder.id}"
        conflicted += 1
        next
      end

      rebuild = entry["same_lineage"] == false
      label   = rebuild ? "new assembly" : "version bump"
      puts "  UPDATE   ##{genome.id} #{old_acc} -> #{new_acc}  (#{label}, #{entry['organism']})"
      if rebuild && genome.reference_fasta_path.present?
        puts "             coordinates change; FASTA/GFF must be rebuilt"
      end

      next unless apply

      Genome.transaction do
        genome.accession_number = new_acc
        genome.paired_accession = entry["new_paired_accession"] if entry["new_paired_accession"].present?
        genome.genome_name      = entry["new_assembly_name"] if entry["new_assembly_name"].present?
        stale_columns.each { |col| genome[col] = nil }
        genome.status  = "pending"
        genome.message = "Accession refreshed #{old_acc} -> #{new_acc} " \
                         "(#{entry['resolution']}); artifacts cleared for rebuild."
        genome.save!

        if purge
          genome.transcripts.delete_all
          genome.genes.delete_all
          genome.chromosomes.delete_all
        end
      end
      changed += 1
    end

    puts
    puts "  updated:   #{changed}"
    puts "  skipped:   #{skipped}"
    puts "  conflicts: #{conflicted}"
    puts "  missing:   #{missing}"
    unless apply
      puts "\nNothing was written. Re-run with APPLY=1 to commit."
    end
  end

  desc "Purge the retired accession's rows/files and rebuild every genome the plan renamed (dry run unless APPLY=1) [ACCESSION=] [LIMIT=n] [KEEP_FILES=1]"
  task :rebuild_accession_plan, [ :plan_path ] => :environment do |_t, args|
    plan_path = args[:plan_path] or abort "usage: rake 'genomes:rebuild_accession_plan[plan.json]'"
    abort "plan not found: #{plan_path}" unless File.exist?(plan_path)

    apply      = ENV["APPLY"].to_s == "1"
    keep_files = ENV["KEEP_FILES"].to_s == "1"
    only       = ENV["ACCESSION"].presence
    limit      = ENV["LIMIT"].presence&.to_i

    plan    = JSON.parse(File.read(plan_path))
    updates = plan.fetch("updates", [])
    updates = updates.select { |e| [ e["old_accession"], e["new_accession"] ].include?(only) } if only
    updates = updates.first(limit) if limit
    abort "no plan entries selected" if updates.empty?

    # What each purge removed, keyed by new accession. Once the old rows are
    # gone nothing in the DB says whether the genome had gene structures, so a
    # resumed run reads the transcript count back from here.
    state_path = plan_path.sub(/\.json\z/i, "") + ".rebuild.json"
    state      = File.exist?(state_path) ? JSON.parse(File.read(state_path)) : {}
    record     = lambda do |acc, fields|
      state[acc] = (state[acc] || {}).merge(fields)
      File.write(state_path, JSON.pretty_generate(state))
    end
    stamp = -> { Time.current.utc.iso8601 }
    num   = ->(count) { ActiveSupport::NumberHelper.number_to_delimited(count) }
    size  = ->(bytes) { ActiveSupport::NumberHelper.number_to_human_size(bytes) }

    puts "Plan generated #{plan['generated_at']} from #{plan['source']}"
    puts "  entries: #{updates.size}   state: #{state_path}"
    puts apply ? "  MODE: APPLY (purging + rebuilding)" : "  MODE: dry run (set APPLY=1 to run)"
    puts "  KEEP_FILES=1: the retired accession's files stay on disk" if keep_files
    puts

    # The build writes each genome's reference FASTA itself, so `reference_fasta:
    # export` — which reads the long-dropped `chromosomes.sequence` — is only a
    # fallback for a database that still has that column. Where it doesn't, there
    # is nothing for the export to read and no point checking for its tools.
    legacy_export = Chromosome.column_names.include?("sequence")

    if apply
      # Fail before the first purge, not after it: every genome below needs the
      # bioservice that builds it, which is the pipeline host when one is set.
      begin
        BioServiceClient.get("/health", url: BioServiceClient.pipeline_url)
      rescue BioServiceClient::Error => e
        abort "bioservice not reachable (#{e.message}); nothing was changed"
      end
      rf_check_tools! if legacy_export
    end

    tally = Hash.new(0)
    failures_in_a_row = 0

    updates.each_with_index do |entry, i|
      old_acc = entry["old_accession"]
      new_acc = entry["new_accession"]
      label   = entry["same_lineage"] == false ? "new assembly" : "version bump"
      puts "[#{i + 1}/#{updates.size}] #{old_acc} -> #{new_acc}  #{entry['organism']} (#{label})"

      genome = entry["genome_id"] ? Genome.find_by(id: entry["genome_id"]) : nil
      genome ||= Genome.find_by(accession_number: new_acc)
      if genome.nil?
        puts "    MISSING: no genomes row"
        tally[:missing] += 1
        next
      elsif genome.accession_number == old_acc
        puts "    NOT APPLIED: row ##{genome.id} still holds #{old_acc}; run genomes:apply_accession_plan first"
        tally[:unapplied] += 1
        next
      elsif genome.accession_number != new_acc
        puts "    SKIP: row ##{genome.id} holds #{genome.accession_number}"
        tally[:skipped] += 1
        next
      end

      # -- 1. purge ---------------------------------------------------------
      stale_genes = stale_accession_rows(Gene, genome)
      counts = {
        chromosomes: stale_accession_rows(Chromosome, genome).count,
        genes:       stale_genes.count,
        transcripts: stale_accession_rows(Transcript, genome).count
      }
      cascades = {
        gene_interactions: GeneInteraction.where(source_gene_id: stale_genes.select(:id))
                                          .or(GeneInteraction.where(target_gene_id: stale_genes.select(:id))).count,
        gene_metabolites:  GeneMetabolite.where(gene_id: stale_genes.select(:id)).count
      }
      paths = keep_files ? [] : retired_accession_paths(old_acc)
      # Decided before the purge: afterwards only the state file knows.
      had_structures = counts[:transcripts].positive? || state.dig(new_acc, "transcripts").to_i.positive?

      if counts.values.sum.zero? && paths.empty?
        puts "    purge: nothing left from #{old_acc}"
      else
        line = "    purge: #{num.(counts[:chromosomes])} chromosomes, #{num.(counts[:genes])} genes, " \
               "#{num.(counts[:transcripts])} transcripts"
        extra = cascades.select { |_k, v| v.positive? }.map { |k, v| "#{num.(v)} #{k}" }
        line += " (+ #{extra.join(', ')} via cascade)" if extra.any?
        puts line
        paths.each { |p| puts "           rm #{p} (#{size.(path_bytes(p))})" }
      end

      if apply && counts.values.sum.positive?
        begin
          Genome.transaction do
            purge_stale_accession_rows!(genome)
            genome.update!(status: "pending",
                           message: "Accession refreshed #{old_acc} -> #{new_acc}; " \
                                    "old rows purged #{Date.current}, rebuild pending.")
          end
        rescue ActiveRecord::InvalidForeignKey => e
          puts "    BLOCKED: #{e.message.lines.first.strip}"
          tally[:blocked] += 1
          next
        rescue StandardError => e
          puts "    purge FAILED: #{e.class}: #{e.message}"
          tally[:failed] += 1
          next
        end
        tally[:purged] += 1
        # Running totals across resumed runs: the audit number is what was removed.
        previous = state[new_acc] || {}
        totals   = counts.to_h { |k, v| [ k.to_s, previous[k.to_s].to_i + v ] }
        record.(new_acc, totals.merge("old_accession" => old_acc, "purged_at" => stamp.()))
      end
      if apply && paths.any?
        paths.each { |p| FileUtils.rm_rf(p) }
        record.(new_acc, "removed_paths" => ((state.dig(new_acc, "removed_paths") || []) + paths.map(&:to_s)).uniq)
      end

      # -- 2. reference build -----------------------------------------------
      if genome.pipeline_complete? && counts.values.sum.zero?
        puts "    build: already complete"
      else
        puts "    build: reference pipeline (chromosomes, genes, cgview/similarity/sourmash)"
      end

      if apply
        begin
          outcome = add_reference_genome!(accession: new_acc, paired: genome.paired_accession.presence,
                                          force: false, async: false)
        rescue BioServiceClient::Unavailable => e
          abort "bioservice unavailable (#{e.message}); stopping so nothing else is purged. Re-run to resume."
        rescue StandardError => e
          puts "    build FAILED: #{e.class}: #{e.message}"
          tally[:failed] += 1
          failures_in_a_row += 1
          abort "#{failures_in_a_row} builds failed in a row; stopping. Re-run to resume." if failures_in_a_row >= 3
          next
        end

        genome.reload
        unless genome.status == "complete"
          # The bioservice refuses sub-chromosome assemblies and marks the row
          # ineligible; anything else here is a build that did not finish.
          puts "    build: not complete (status=#{genome.status.inspect}) #{genome.message}"
          tally[genome.status == "ineligible" ? :ineligible : :failed] += 1
          next
        end
        failures_in_a_row = 0
        if outcome == :built
          tally[:rebuilt] += 1
          record.(new_acc, "rebuilt_at" => stamp.())
          if genome.message.to_s.start_with?("Accession refreshed")
            genome.update_columns(message: "Accession refreshed #{old_acc} -> #{new_acc}; rebuilt #{Date.current}.")
          end
        else
          tally[:already_built] += 1
        end
      end

      # -- 3. reference FASTA -------------------------------------------------
      # Written by the build itself, under the new accession. Checked for every
      # genome rather than only the ones the plan flagged: `has_reference_fasta`
      # describes what the retired accession had, and a genome that lacked one
      # before should still come out of a rebuild with one.
      puts "    fasta: written by the build"
      if apply
        if fasta_on_disk?(genome)
          tally[:fasta] += 1
          record.(new_acc, "fasta_at" => stamp.())
        elsif legacy_export
          puts "    fasta: build produced none; falling back to reference_fasta:export"
          # The export task selects on ENV["ACCESSION"]; restore it afterwards so
          # this loop does not clobber the caller's own filter.
          outer = ENV["ACCESSION"]
          begin
            ENV["ACCESSION"] = new_acc
            Rake::Task["reference_fasta:export"].reenable
            Rake::Task["reference_fasta:export"].invoke
          ensure
            ENV["ACCESSION"] = outer
          end
          genome.reload
          if fasta_on_disk?(genome)
            tally[:fasta] += 1
            record.(new_acc, "fasta_at" => stamp.())
          else
            puts "    fasta: FAILED (see the export output above)"
            tally[:fasta_failed] += 1
          end
        else
          puts "    fasta: FAILED — the build recorded no reference FASTA"
          tally[:fasta_failed] += 1
        end
      end

      # -- 4. gene structures -------------------------------------------------
      if had_structures
        puts "    genes: reload exon/intron structure (had transcripts before the refresh)"
        if apply
          if genome.transcripts.exists?
            puts "    genes: transcripts already present"
          else
            begin
              result = load_gene_structures!(genome)
              puts "    genes: #{num.(result.inserted)} transcripts loaded"
              tally[:structures] += 1
              record.(new_acc, "gene_structures_at" => stamp.())
            rescue StandardError => e
              puts "    genes: FAILED: #{e.class}: #{e.message}"
              tally[:structures_failed] += 1
            end
          end
        end
      end
    end

    puts
    puts "  purged:            #{tally[:purged]}"
    puts "  rebuilt:           #{tally[:rebuilt]}   (already built: #{tally[:already_built]})"
    puts "  fasta exported:    #{tally[:fasta]}"
    puts "  gene structures:   #{tally[:structures]}"
    puts "  ineligible:        #{tally[:ineligible]}" if tally[:ineligible].positive?
    puts "  skipped:           #{tally[:skipped]}   unapplied: #{tally[:unapplied]}   missing: #{tally[:missing]}"
    puts "  blocked (FK):      #{tally[:blocked]}" if tally[:blocked].positive?
    puts "  failed:            builds #{tally[:failed]}, fasta #{tally[:fasta_failed]}, gene structures #{tally[:structures_failed]}"
    review = plan.fetch("review", []).size
    puts "  review-only entries in the plan (untouched): #{review}" if review.positive?
    puts "\nNothing was changed. Re-run with APPLY=1 to purge and rebuild." unless apply

    problems = tally.values_at(:failed, :fasta_failed, :structures_failed, :blocked).sum
    abort "#{problems} genome step(s) did not complete; re-run to retry them." if apply && problems.positive?
  end
end

# Rows an ingest writes for a genome are stamped with the accession it was
# built under (`genome_accession`), so after a rename the retired assembly's
# rows are simply the ones not carrying the current accession. IS DISTINCT FROM
# keeps NULL-stamped rows (legacy imports) in the stale set, and rows a partial
# rebuild already wrote under the new accession out of it.
def stale_accession_rows(model, genome)
  model.where(genome_id: genome.id)
       .where("genome_accession IS DISTINCT FROM ?", genome.accession_number)
end

# Deletes the stale rows in dependency order (transcripts hang off genes with
# no foreign key; genes nullify onto chromosomes) inside one savepoint, so a
# failure leaves the genome — and any enclosing transaction — as it was.
# `alleles` still reference chromosomes with a plain foreign key: that raises
# ActiveRecord::InvalidForeignKey and is left to the caller — those genomes
# need their variant data dealt with first. Postgres cascades gene_interactions
# and gene_metabolites off the genes.
def purge_stale_accession_rows!(genome)
  Genome.transaction(requires_new: true) do
    {
      transcripts: stale_accession_rows(Transcript, genome).delete_all,
      genes:       stale_accession_rows(Gene, genome).delete_all,
      chromosomes: stale_accession_rows(Chromosome, genome).delete_all
    }
  end
end

# Everything still on disk under a retired accession: its directory in any
# taxonomy group of the genomes root (the bioservice's own fallback search), the
# flat pre-taxonomy layout, and the legacy similarity bucket. The accession is
# checked first because the result is handed to rm_rf.
def retired_accession_paths(accession)
  raise ArgumentError, "not an assembly accession: #{accession.inspect}" unless accession.to_s.match?(/\AGC[AF]_\d+\.\d+\z/)

  root = genomes_root
  dirs = [ root.join(accession) ] + Dir.glob(root.join("*", accession).to_s).map { |p| Pathname.new(p) }

  data  = ENV["DATA_DIR"].presence ? Pathname.new(ENV["DATA_DIR"]) : Rails.root.join("data")
  files = [ "#{accession}_similarity.tsv", "#{accession}.tsv" ].map { |name| data.join("similarity_data", name) }

  dirs.select(&:directory?) + files.select(&:file?)
end

def fasta_on_disk?(genome)
  path = genome.reference_fasta_path
  path.present? && File.exist?(path.to_s)
end

def path_bytes(path)
  return path.size unless path.directory?

  Dir.glob(path.join("**", "*").to_s, File::FNM_DOTMATCH).sum { |f| File.file?(f) ? File.size(f) : 0 }
end
