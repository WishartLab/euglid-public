require "shellwords"

# Build a smaller VEP cache for a host that cannot hold the full one (E12).
#
#   bundle exec rake vep:status
#   bundle exec rake vep:condense DEST=/mnt/data/euglid/derived/vep-condensed
#
# The merged GRCh38 cache is a 30 GB download that extracts to more. The dev host
# has one 936 GB disk shared with everything else it runs, and the catalogs
# already on it are 33 GB; adding the full cache there is not a sensible use of
# the space.
#
# **What can be dropped, and why it is safe.** An indexed cache holds three kinds
# of file per megabase chunk:
#
#   1-1000000.gz       transcripts — structure, sequence, MANE and canonical flags
#   1-1000000_var.gz   known variants at those coordinates (dbSNP, COSMIC, ClinVar)
#   1-1000000_reg.gz   regulatory features
#   all_vars.gz(.csi)  the same variation data, indexed for range queries
#
# `VepSource` asks for consequences, HGVS, MANE and canonical. It does not pass
# `--check_existing`, so nothing reads the variation files, and it does not pass
# `--regulatory`, so nothing reads the regulatory ones. They are the majority of
# the bytes and none of the answer.
#
# **This is a real reduction in capability, not a free win**, which is why it is
# recorded rather than merely done. A condensed cache cannot ever answer "is this
# a known variant" or "does this fall in a promoter" from VEP. Those questions are
# answered here by our own ClinVar, gnomAD and ENCODE catalogs, which is why the
# trade is worth making — but a future change that adds `--check_existing` would,
# on a condensed cache, get *silence* rather than an error. So the condensed tree
# carries a `condensed.json` saying what is not in it, `VepSource.available()`
# reports the flavour, and the source refuses the options it cannot honour.
module VepTaskSupport
  module_function

  def catalog_root = ENV.fetch("VARIANT_CATALOG_ROOT", "/mnt/data/euglid/derived/variant_annotations/v1")
  def cache_dir = ENV["VEP_CACHE_DIR"].presence || File.join(catalog_root, "vep")

  # Everything a consequence/HGVS run never opens.
  DROPPED = %w[*_var.gz *_reg.gz all_vars.gz all_vars.gz.csi all_reg.gz].freeze

  def species_dirs
    Dir.glob(File.join(cache_dir, "homo_sapiens*")).select { |p| File.directory?(p) }
  end

  def bytes(paths) = paths.sum { |p| File.size?(p).to_i }

  def droppable
    species_dirs.flat_map do |dir|
      DROPPED.flat_map { |pattern| Dir.glob(File.join(dir, "**", pattern)) }
    end
  end

  def all_files
    species_dirs.flat_map { |dir| Dir.glob(File.join(dir, "**", "*")).reject { |p| File.directory?(p) } }
  end
end

namespace :vep do
  desc "What VEP cache is on this host, and what a condensed copy would weigh"
  task :status do
    dir = VepTaskSupport.cache_dir
    unless File.directory?(dir)
      abort "no VEP cache directory at #{dir}"
    end

    species = VepTaskSupport.species_dirs
    tarballs = Dir.glob(File.join(dir, "*.tar.gz"))
    if species.empty?
      puts "  #{dir}"
      tarballs.each { |t| puts format("  %s  %.1f GB — downloaded, NOT extracted", File.basename(t), File.size(t) / 1e9) }
      puts "  A tarball is not a cache. The VEP stage reports itself unavailable"
      puts "  and is skipped until this is extracted."
      next
    end

    total = VepTaskSupport.bytes(VepTaskSupport.all_files)
    drop = VepTaskSupport.bytes(VepTaskSupport.droppable)
    condensed = File.exist?(File.join(dir, "condensed.json"))

    puts "  #{dir}"
    species.each { |s| puts "  #{File.basename(s)}" }
    puts format("  %6.1f GB total", total / 1e9)
    puts format("  %6.1f GB variation and regulatory — droppable", drop / 1e9)
    puts format("  %6.1f GB transcripts and metadata — required", (total - drop) / 1e9)
    puts "  already condensed" if condensed
  end

  desc "Copy the cache without variation or regulatory data (DEST=dir)"
  task :condense do
    dest = ENV["DEST"].presence or abort "DEST=<dir> is required"
    source = VepTaskSupport.cache_dir
    species = VepTaskSupport.species_dirs
    abort "no extracted cache under #{source}" if species.empty?

    excludes = VepTaskSupport::DROPPED.flat_map { |p| [ "--exclude", p ] }
    FileUtils.mkdir_p(dest)

    puts "── condensing #{source} ─────────"
    species.each do |dir|
      puts "  #{File.basename(dir)}"
      # Trailing slash on the source: copy the directory's contents into a
      # directory of the same name, not a nested duplicate.
      #
      # `--delete`, because re-condensing into an existing DEST after a cache
      # upgrade would otherwise leave the previous release's chunk files sitting
      # beside the new ones, and VEP would read whichever the index points at.
      ok = system("rsync", "-a", "--delete", "--info=stats2", *excludes,
                  "#{dir}/", File.join(dest, File.basename(dir)) + "/")
      abort "rsync failed for #{dir}" unless ok
    end

    # Anything at the top of the cache that is not a species tree or the tarball:
    # chr_synonyms.txt and friends, which VEP reads on every run.
    Dir.glob(File.join(source, "*")).each do |path|
      next if File.directory?(path) || path.end_with?(".tar.gz")
      FileUtils.cp(path, dest)
    end

    File.write(File.join(dest, "condensed.json"), JSON.pretty_generate(
      "condensed_from" => source,
      "excluded" => VepTaskSupport::DROPPED,
      # Named so the next reader does not have to infer it from a glob list.
      "cannot_answer" => [
        "co-located known variants (--check_existing)",
        "regulatory features (--regulatory)"
      ],
      "built_at" => Time.now.utc.iso8601
    ))

    kept = `du -sb #{Shellwords.escape(dest)}`.split.first.to_i
    puts format("  → %s  %.1f GB", dest, kept / 1e9)
    puts "  ship it with:"
    puts "    rsync -a --info=progress2 #{dest}/ ubuntu@<host>:<catalog root>/vep/"
    puts "  and set VEP_CACHE_DIR there if it does not live under the catalog root."
  end
end
