require "shellwords"

# Project gnomAD's all-sites allele-number release into a tabix-queryable catalog
# (E6), and record what the projection measured.
#
#   bundle exec rake gnomad_an:project DATASET=exomes
#   bundle exec rake gnomad_an:project DATASET=genomes
#   bundle exec rake gnomad_an:status
#
# The release ships one row per base of the callable genome, keyed by a
# `chr1:11719` locus string. That is not a shape tabix can index: it needs the
# contig and the position in separate columns. The projection splits the locus and
# nothing else — every other column is passed through untouched, so the exome
# file keeps its four capture-region flags and the genome file stays two columns
# wide. CallabilitySource reads columns 4 and 5 only when they are there.
#
# Why this exists as a task at all: the exomes catalog was projected by hand on
# 2026-09-08 and the command was never written down. `structural_catalogs.rake`
# says the same thing about the ten CNV catalogs that preceded it. A catalog whose
# build cannot be repeated is a catalog nobody can correct, re-derive against a
# newer release, or reproduce on a second host.
#
# **The denominator is measured, not quoted.** `gnomad_callable_fraction` is
# AN divided by the largest AN the release actually reached, which is a property
# of the file rather than of the paper describing it — samples get dropped from a
# callset between the publication of a sample count and the release of a VCF. So
# the projection scans for the maximum as it writes and leaves it in a manifest
# beside the catalog, and the Python source prefers that number to its own
# built-in constant.
module GnomadAnTaskSupport
  module_function

  def catalog_root = ENV.fetch("VARIANT_CATALOG_ROOT", "/mnt/data/euglid/derived/variant_annotations/v1")
  def annotations_root = ENV.fetch("VARIANT_ANNOTATIONS_ROOT", "/mnt/data/euglid/annotations")

  DATASETS = %w[exomes genomes].freeze

  def out_dir = File.join(catalog_root, "projected", "gnomad_an")
  def out_path(dataset) = File.join(out_dir, "#{dataset}.an.tsv.bgz")
  def manifest_path(dataset) = File.join(out_dir, "#{dataset}.an.manifest.json")

  def source_path(dataset)
    explicit = ENV["SOURCE"].presence
    return explicit if explicit

    File.join(annotations_root, "gnomAD", "source", "GRCh38", "v4.1.1", dataset,
              "gnomad.#{dataset}.v4.1.allele_number_all_sites.tsv.bgz")
  end

  # Splitting `chr1:11719` into two columns and counting the maximum, in awk.
  #
  # Reading three billion rows through Ruby would take most of a day; awk holds
  # the whole pipeline at the speed of one core, which is where it belongs. The
  # tally goes to stderr because stdout is the catalog.
  #
  # Assigning to $1 makes awk rebuild the record with OFS, so every trailing
  # column survives without being named — the exome file's four capture-region
  # flags are carried through by not being mentioned.
  AWK = <<~AWK.freeze
    NR == 1 && $1 == "locus" { next }
    {
      an = $2 + 0
      if (an > max) max = an
      n++
      sub(/:/, "\\t", $1)
      print
    }
    END { printf "%d\\t%d\\n", n, max > "/dev/stderr" }
  AWK

  # Decompress with bgzip rather than gzip: the source is bgzf, and bgzip
  # parallelises the read.
  def project!(dataset, source, threads)
    partial = "#{out_path(dataset)}.part"
    tally = "#{partial}.tally"

    pipeline = [
      Shellwords.join([ HtslibTools.bgzip, "-@", threads.to_s, "-dc", source ]),
      # The tally redirect belongs to *this* stage, not to the pipeline: a
      # trailing `2>` binds only to the last command, which would send awk's
      # counts to the terminal and leave the tally file empty.
      "#{Shellwords.join([ 'awk', "-F\t", '-v', "OFS=\t", AWK ])} 2> #{Shellwords.escape(tally)}",
      "#{Shellwords.escape(HtslibTools.bgzip)} -@ #{threads} -c"
    ].join(" | ")

    # `pipefail`, or a decompression error partway through leaves a truncated
    # catalog that indexes cleanly and reads as a callset with a missing tail.
    # Explicitly bash: /bin/sh is dash here, and dash has no pipefail.
    ok = system("bash", "-c",
                "set -o pipefail; #{pipeline} > #{Shellwords.escape(partial)}")
    abort "projection failed; see #{tally}" unless ok

    rows, max_an = File.read(tally).split("\t").map(&:to_i)
    abort "projection produced no rows" if rows.to_i.zero?

    FileUtils.rm_f(tally)
    FileUtils.mv(partial, out_path(dataset))
    [ rows, max_an ]
  end
end

namespace :gnomad_an do
  desc "Project a gnomAD all-sites AN release into projected/gnomad_an (DATASET=exomes|genomes)"
  task project: :environment do
    dataset = ENV["DATASET"].presence or abort "DATASET=#{GnomadAnTaskSupport::DATASETS.join('|')} is required"
    abort "unknown DATASET #{dataset}" unless GnomadAnTaskSupport::DATASETS.include?(dataset)

    source = GnomadAnTaskSupport.source_path(dataset)
    abort "no such source: #{source}" unless File.exist?(source)

    threads = (ENV["THREADS"].presence || 6).to_i
    FileUtils.mkdir_p(GnomadAnTaskSupport.out_dir)
    output = GnomadAnTaskSupport.out_path(dataset)

    if File.exist?(output) && ENV["FORCE"].blank?
      abort "#{output} exists; FORCE=1 to rebuild"
    end

    puts "── projecting gnomAD #{dataset} all-sites AN ─────────"
    puts "  #{source}"
    started = Time.current
    rows, max_an = GnomadAnTaskSupport.project!(dataset, source, threads)

    puts "  indexing"
    system(HtslibTools.tabix, "-f", "-s1", "-b2", "-e2", output, exception: true)

    File.write(GnomadAnTaskSupport.manifest_path(dataset), JSON.pretty_generate(
      "dataset" => dataset,
      "source" => source,
      "rows" => rows,
      # The effective denominator: what the best-covered site in this release
      # actually reached. Quoted sample counts are not this number.
      "max_an" => max_an,
      "built_at" => started.utc.iso8601,
      "seconds" => (Time.current - started).round
    ))

    puts "  #{rows} rows · max AN #{max_an} (#{max_an / 2} samples at that site)"
    puts "  → #{output}"
  end

  desc "What the callability catalog has, and what it therefore cannot answer"
  task status: :environment do
    GnomadAnTaskSupport::DATASETS.each do |dataset|
      path = GnomadAnTaskSupport.out_path(dataset)
      unless File.exist?(path)
        puts format("  %-8s absent", dataset)
        next
      end
      index = File.exist?("#{path}.tbi") ? "indexed" : "NO TABIX INDEX"
      manifest = GnomadAnTaskSupport.manifest_path(dataset)
      detail = File.exist?(manifest) ? JSON.parse(File.read(manifest)) : {}
      puts format("  %-8s %5.1f GB · %s · %s rows · max AN %s",
                  dataset, File.size(path) / 1e9, index,
                  detail["rows"] || "?", detail["max_an"] || "unrecorded")
    end
    unless File.exist?(GnomadAnTaskSupport.out_path("genomes"))
      puts "  Without the genomes catalog a non-coding variant gets no callability"
      puts "  measurement at all, and PM2 falls back to the mappability heuristic."
    end
  end
end
