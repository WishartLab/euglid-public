# GIAB's difficult regions as a genomic-context track, beside the UCSC repeat
# and segmental-duplication tracks under derived/variant_annotations/v1/context
# (bioservice variants/sources/genomic_context.py). The call-confidence verdict
# reads its flag, `in_giab_difficult`, as one of its site checks
# (docs/VARIANT_PIPELINE.md, "Call confidence").
#
# The source is Genome in a Bottle's stratifications v3.6 for GRCh38: the union
# file `GRCh38_alldifficultregions.bed.gz` (4,841,150 regions), less the
# stretches that are in it for GC content alone. GC below 25% or above 65%
# (`gclt25orgt65_slop50`) and GIAB's GC-rich "bad promoters" make a region
# harder to cover, not harder to genotype, and the reads check covers depth. On
# the public example they were the only flag on the planted KCNQ2 call and on
# DLL4, both with clean reads (2026-12-08; the user chose to leave GC out). A GC
# stretch that is also low-mappability or a segmental duplication, a tandem
# repeat or homopolymer, or one of GIAB's other difficult regions stays.
#
# GIAB's README does not list the union's parts, and its files are not quite
# them (the union leaves out 17.6 Mb of allOtherDifficultregions and holds
# 2.3 Mb of chrX/Y regions none of these covers), so the track starts from the
# union and subtracts, rather than rebuilding it from parts: bedtools merge and
# subtract, chr1-22, X and Y only. Every file is fetched, checked against the
# sha256 recorded here (each also matches GIAB's genome-stratifications-md5s.txt),
# and the track is written as the other context tracks are (bgzip with a tabix
# index, plus a manifest naming the release and what was left out), so a host
# builds the same file from this repository.
module GiabDifficultTaskSupport
  module_function

  RELEASE = "v3.6".freeze
  BASE_URL = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/" \
             "#{RELEASE}/GRCh38@all".freeze
  # [directory, file, sha256]
  UNION = [ "Union", "GRCh38_alldifficultregions.bed.gz",
            "7cc5f35717ffeed7032ee7a88e063d0cd78510fa8322e5d747fed3f0b2e5becd" ].freeze
  GC_CONTENT = [
    [ "GCcontent", "GRCh38_gclt25orgt65_slop50.bed.gz",
      "27a2f1f5c2225060ea1a9ec8057c4662278bed9e6a6e062caa9f16b5192c80a4" ],
    [ "FunctionalTechnicallyDifficult", "GRCh38_BadPromoters.bed.gz",
      "9d73fcc47771092f2bc64ea96097da1211be38f559f7b2d6f573d94bdc9d4a39" ]
  ].freeze
  STILL_DIFFICULT = [
    [ "Union", "GRCh38_alllowmapandsegdupregions.bed.gz",
      "dfcfbbe52e10daa94522087f0e7c4d183da5595379c47845e2c38e594bcb9252" ],
    [ "LowComplexity", "GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz",
      "f548d0ca1568d66b434717703d126245ecd3c58c2ea49a773820b4fb6fe4569f" ],
    [ "OtherDifficult", "GRCh38_allOtherDifficultregions.bed.gz",
      "fe22df21db8f2559c5632478892cb2d4f8be3b919b9f31b165f0ec2838e81ca6" ]
  ].freeze
  # The release string the annotation reports (and the annotation cache keys on):
  # a track built differently must not be served from rows the old one wrote.
  LABEL = "alldifficultregions less GC content".freeze
  CONTIGS = /\Achr([1-9]|1\d|2[0-2]|X|Y)\z/

  def catalog_root = ENV.fetch("VARIANT_CATALOG_ROOT", "/mnt/data/euglid/derived/variant_annotations/v1")
  def annotations_root = ENV.fetch("VARIANT_ANNOTATIONS_ROOT", "/mnt/data/euglid/annotations")
  def source_dir = File.join(annotations_root, "giab", "stratifications", RELEASE)
  def output_path = File.join(catalog_root, "context", "giab_difficult.bed.bgz")
  def url_for(directory, file) = "#{BASE_URL}/#{directory}/#{file}"

  def fetch!(directory, file, sha256)
    path = File.join(source_dir, file)
    unless File.file?(path)
      FileUtils.mkdir_p(source_dir)
      partial = "#{path}.part"
      system("curl", "-fsSL", "--retry", "3", "-o", partial, url_for(directory, file), exception: true)
      File.rename(partial, path)
    end
    digest = Digest::SHA256.file(path).hexdigest
    abort "#{path} is not GIAB #{RELEASE}'s #{file} (sha256 #{digest}); delete it and re-run" if digest != sha256
    path
  end

  # The files' regions as one sorted, merged BED. bgzip reads them, not Zlib or
  # bedtools: each is many gzip members, and a plain gzip reader stops at the end
  # of the first (3,124 of the union's 4,841,150 regions).
  def merged!(paths, out)
    statuses = Open3.pipeline([ HtslibTools.bgzip, "-dc", *paths ], [ "cut", "-f1-3" ],
                              [ "sort", "-k1,1", "-k2,2n", "-S", "1G" ],
                              [ HtslibTools.bedtools, "merge", "-i", "stdin" ], out: out)
    raise "merging #{paths.map { |p| File.basename(p) }.join(', ')} failed" unless statuses.all?(&:success?)

    out
  end

  def subtract!(from, away, out)
    system(HtslibTools.bedtools, "subtract", "-a", from, "-b", away, out: out, exception: true)
    out
  end

  def bases(path)
    File.foreach(path).sum do |line|
      _chrom, start, stop = line.split("\t")
      stop.to_i - start.to_i
    end
  end

  def build!
    union = fetch!(*UNION)
    gc = GC_CONTENT.map { |source| fetch!(*source) }
    still = STILL_DIFFICULT.map { |source| fetch!(*source) }

    FileUtils.mkdir_p(File.dirname(output_path))
    Dir.mktmpdir("giab_difficult", File.dirname(output_path)) do |work|
      union_bed = merged!([ union ], File.join(work, "union.bed"))
      gc_bed = merged!(gc, File.join(work, "gc.bed"))
      still_bed = merged!(still, File.join(work, "still.bed"))
      gc_only = subtract!(gc_bed, still_bed, File.join(work, "gc_only.bed"))
      track = subtract!(union_bed, gc_only, File.join(work, "track.bed"))

      plain = File.join(work, "track.chroms.bed")
      kept = 0
      File.open(plain, "w") do |dst|
        File.foreach(track) do |line|
          next unless line.split("\t", 2).first.match?(CONTIGS)

          dst.write(line)
          kept += 1
        end
      end
      system(HtslibTools.bgzip, "-f", "-c", plain, out: output_path, exception: true)
      system(HtslibTools.tabix, "-f", "-p", "bed", output_path, exception: true)
      sources = [ UNION, *GC_CONTENT, *STILL_DIFFICULT ].map do |directory, file, sha256|
        { "file" => file, "url" => url_for(directory, file), "sha256" => sha256 }
      end
      File.write("#{output_path}.manifest.json", JSON.pretty_generate(
        "source" => union, "release" => RELEASE, "file" => LABEL, "build" => "GRCh38",
        "sources" => sources,
        "left_out" => "union regions difficult only for GC content (gclt25orgt65_slop50, BadPromoters), " \
                      "kept where low-mappability/segdup, tandem repeat/homopolymer or other-difficult strata also cover them",
        "union_bases" => bases(union_bed), "gc_only_bases" => bases(gc_only), "track_bases" => bases(track),
        "records" => kept, "output" => output_path, "output_size" => File.size(output_path),
        "output_sha256" => Digest::SHA256.file(output_path).hexdigest,
        "built_by" => "rake annotations:build_giab_difficult", "created_at" => Time.current.utc.iso8601
      ))
      kept
    end
  end
end

namespace :annotations do
  desc "Fetch GIAB stratifications v3.6 (GRCh38 alldifficultregions less GC content) and build the giab_difficult " \
       "context track. FORCE=1 to rebuild"
  task build_giab_difficult: :environment do
    require "digest"
    require "json"
    require "open3"
    require "tmpdir"
    support = GiabDifficultTaskSupport
    if File.file?(support.output_path) && ENV["FORCE"].blank?
      puts "#{support.output_path} is up to date (FORCE=1 to rebuild)"
      next
    end

    started = Time.current
    kept = support.build!
    puts format("giab_difficult  %d regions  %.1fs  %s", kept, Time.current - started, support.output_path)
  end
end
