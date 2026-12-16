# Maintenance tasks for fixing on-disk file paths stored in the database.
#
# Several columns store ABSOLUTE paths to files under `euglid/data/`:
#
#   genomes.cgview_json_path
#   genomes.similarity_tsv_path
#   genomes.sourmash_signature_path
#   jobs.genome_file_path
#   jobs.rnaseq_file_path
#
# When a database dump is restored on another machine (or the repo is cloned
# to a different location), those absolute paths still point at the *original*
# machine and no longer resolve. This task re-anchors every stored path by
# matching the portable `data/genomes/...` or `data/uploads/...` tail and
# re-rooting it onto the current genomes / uploads directory.
#
# By default it anchors to this machine's `Rails.root/data` directory. When the
# data lives OUTSIDE the project (e.g. a fixed server path that survives
# Capistrano deploys instead of a linked directory), point it at the real
# location with the SAME env vars the bioservice reads, so both stay in sync:
#
#   GENOMES_DIR=/apps/euglid/euglid-data/genomes   # persistent per-genome files
#   UPLOADS_DIR=/apps/euglid/euglid-data/uploads   # per-job uploads (optional)
#
# On the server these normally live in the shared `.env`, so dotenv exposes them
# to this task automatically — no need to pass them on the command line.
#
# It is idempotent: paths already rooted at the target directory are left as-is.
#
#   bundle exec rake data:relocate_paths            # rewrite in place
#   bundle exec rake data:relocate_paths DRY_RUN=1  # preview, change nothing
#
# To change between two roots whose names do not contain a portable
# `/data/genomes/` or `/data/uploads/` segment, provide both prefixes:
#
#   bundle exec rake data:relocate_paths \
#     OLD_ROOT=/home/ubuntu/euglid-data \
#     NEW_ROOT=/apps/euglid/euglid-data \
#     DRY_RUN=1
#
# After restoring a shared dump (or moving the data dir), the typical sequence is:
#
#   bundle exec rake data:relocate_paths
#   bundle exec rake data:check_paths               # report any missing files

namespace :data do
  # genomes/columns and jobs/columns whose values are absolute file paths.
  # Built lazily inside tasks so the model constants resolve after the Rails
  # environment has loaded.
  def data_path_columns
    {
      Genome => %i[cgview_json_path similarity_tsv_path sourmash_signature_path proteome_signature_path
                   reference_fasta_path reference_fai_path],
      Job    => %i[genome_file_path rnaseq_file_path]
    }
  end

  # Root directory for persistent per-genome artifacts (signatures, CGView JSON,
  # similarity TSVs). Honors GENOMES_DIR (the bioservice's own override) so the
  # DB paths, the bioservice's writes, and this task all agree; defaults to the
  # in-project Rails.root/data/genomes.
  def genomes_root
    dir = ENV["GENOMES_DIR"].presence
    dir ? Pathname.new(dir) : Rails.root.join("data", "genomes")
  end

  # Root directory for per-job uploads. Honors UPLOADS_DIR; defaults to the
  # in-project Rails.root/data/uploads.
  def uploads_root
    dir = ENV["UPLOADS_DIR"].presence
    dir ? Pathname.new(dir) : Rails.root.join("data", "uploads")
  end

  def explicit_data_roots
    old_root = ENV["OLD_ROOT"].presence&.chomp("/")
    new_root = ENV["NEW_ROOT"].presence&.chomp("/")

    if old_root.present? != new_root.present?
      abort("OLD_ROOT and NEW_ROOT must be provided together.")
    end

    return nil unless old_root
    abort("OLD_ROOT and NEW_ROOT must be absolute paths.") unless old_root.start_with?("/") && new_root.start_with?("/")
    abort("OLD_ROOT and NEW_ROOT must be different.") if old_root == new_root

    [ old_root, new_root ]
  end

  # Re-anchor a stored path onto the configured genomes / uploads root. Matches
  # the last `data/genomes/...` or `data/uploads/...` segment so it works no
  # matter where the original or current repo lives, and routes each kind to its
  # own root (genomes and uploads can live in different places). Returns nil for
  # blank input and the original string for paths with no recognizable tail
  # (which is also what keeps it idempotent for already-relocated paths).
  def reanchor_data_path(path)
    return nil if path.blank?

    if (roots = explicit_data_roots)
      old_root, new_root = roots
      return new_root if path == old_root
      return "#{new_root}#{path.delete_prefix(old_root)}" if path.start_with?("#{old_root}/")
    end

    if (tail = path[%r{(?:^|/)data/genomes/(.+)\z}, 1])
      genomes_root.join(tail).to_s
    elsif (tail = path[%r{(?:^|/)data/uploads/(.+)\z}, 1])
      uploads_root.join(tail).to_s
    else
      path
    end
  end

  desc "Re-anchor absolute DB file paths (optional OLD_ROOT + NEW_ROOT; DRY_RUN=1 to preview)"
  task relocate_paths: :environment do
    dry_run = ENV["DRY_RUN"].present?
    puts "Re-anchoring data paths#{' (DRY RUN)' if dry_run}"
    if (roots = explicit_data_roots)
      puts "  prefix: #{roots.first} -> #{roots.last}"
    else
      puts "  genomes -> #{genomes_root}"
      puts "  uploads -> #{uploads_root}"
    end

    data_path_columns.each do |model, columns|
      changed = 0
      skipped = 0

      model.find_each(batch_size: 200) do |record|
        updates = {}

        columns.each do |column|
          current = record[column]
          next if current.blank?

          rewritten = reanchor_data_path(current)
          next if rewritten == current

          updates[column] = rewritten
          puts "  #{model.name}##{record.id} #{column}:"
          puts "    - #{current}"
          puts "    + #{rewritten}"
        end

        if updates.any?
          record.update_columns(updates) unless dry_run
          changed += 1
        else
          skipped += 1
        end
      end

      verb = dry_run ? "would update" : "updated"
      puts "#{model.name}: #{verb} #{changed} record(s), #{skipped} unchanged."
    end

    puts "Done.#{' (no changes written — DRY RUN)' if dry_run}"
  end

  desc "Report DB-referenced data files that are missing on disk"
  task check_paths: :environment do
    missing = 0
    checked = 0

    data_path_columns.each do |model, columns|
      model.find_each(batch_size: 200) do |record|
        columns.each do |column|
          path = record[column]
          next if path.blank?

          checked += 1
          next if File.exist?(path)

          missing += 1
          puts "MISSING  #{model.name}##{record.id} #{column}: #{path}"
        end
      end
    end

    puts "Checked #{checked} path(s); #{missing} missing."
    abort("Some referenced files are missing on disk.") if missing.positive?
  end
end
