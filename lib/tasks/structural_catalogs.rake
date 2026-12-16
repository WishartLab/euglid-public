# Derived interval catalogs for the CNV track: one repair and one addition.
#
# Eleven CNV catalogs already exist under derived/variant_annotations/v1 and ten
# of them are fine. This task exists for the eleventh, and for the one nobody
# could build.
#
# `dgv_gold.bed.bgz` was built from the GFF3's `start`/`end` columns. For this
# file those are the *inner* bounds of a merged region and for two thirds of its
# 113,556 records they are equal, so the interval has zero length and can never
# reciprocally overlap anything. The gold standard is the strongest benign
# evidence in the CNV workflow and it was 67% inert.
#
# The fix is `outer_start`/`outer_end` — the widest extent consistent with the
# merge. Taking the inner bounds understates the region and, where they collapse,
# erases it.
#
# The addition is `clinvar_sv`, which stands in for DECIPHER.
#
# Every other CNV catalog here describes healthy or unselected cohorts — DGV,
# gnomAD SV, DECIPHER's *population* track. The workflow's step 4 needs the
# opposite polarity: CNVs seen in affected individuals, where a match at the same
# size or smaller is evidence of pathogenicity. DECIPHER's patient variants sit
# behind a data-access agreement and are not redistributed, including by dbVar,
# so that column could not be filled from anything on this disk.
#
# dbVar nstd102 is ClinVar's structural variants: 84,322 CNV calls, 35,135 of
# them classified pathogenic or likely pathogenic by a clinical laboratory, each
# carrying its ClinVar accession. Public, no agreement, and published against
# GCF_000001405.40 — the same assembly build as everything else here.
#
# It is not the same evidence as DECIPHER. DECIPHER gives a patient phenotype to
# compare against; this gives a laboratory's classification. For "has an affected
# individual been reported with this CNV", a classification is the stronger
# statement; for phenotype matching it is no substitute at all, and the scorer
# has to treat it accordingly.
#
# It is a rake task rather than a one-off script because the scripts that built
# the other ten were never committed: their manifests record what was produced
# but not how, so nothing there can be rebuilt from this repository. That is
# worth not repeating.
#
# Output shape, matching the catalogs already in place:
#
#   chrom  start  end  id  kind  frequency  payload
#
# `kind` stays the source's own vocabulary (`Gain`/`Loss`), as every sibling
# catalog does; StructuralSource owns the mapping to a common direction.

# Helpers live in a module rather than as bare `def`s in the namespace, which
# would define them on Object. Constants are read inside method bodies, never at
# parse time: the rake file is loaded before eager loading, so touching an
# autoloaded constant here would raise NameError on every rails command.
module StructuralCatalogTaskSupport
  module_function

  def catalog_root = ENV.fetch("VARIANT_CATALOG_ROOT", "/mnt/data/euglid/derived/variant_annotations/v1")
  def annotations_root = ENV.fetch("VARIANT_ANNOTATIONS_ROOT", "/mnt/data/euglid/annotations")

  # DGV's subtype vocabulary, collapsed to copy-number direction. Insertions,
  # inversions and complex rearrangements are deliberately dropped: they are not
  # copy-number changes, and carrying them would let a deletion match an ALU
  # insertion on position alone.
  KINDS = {
    "deletion" => "loss", "loss" => "loss",
    "duplication" => "gain", "gain" => "gain",
    "gain+loss" => "both"
  }.freeze

  # The VCF SVTYPE vocabulary, same rule: copy-number direction only.
  SVTYPE_KINDS = { "DEL" => "loss", "DUP" => "gain", "CNV" => "both" }.freeze

  # RefSeq genes as intervals, collapsed from ANNOVAR's transcript table.
  #
  # ClinGen CNV sections 1 and 3 are both gene questions — does the CNV contain a
  # functionally important element, and how many protein-coding genes does it
  # cover — and neither can be answered from the consequence engine. avinput.py
  # deliberately skips symbolic ALTs, because a `<DEL>` converted as if it were a
  # substitution is silently wrong, so a CNV reaches the annotator with no gene at
  # all. That also keeps every CNV out of compound-het detection, which groups on
  # the gene symbol in the payload.
  #
  # Collapsed per *locus*, not per symbol. Taking min(txStart)..max(txEnd) over
  # every transcript sharing a name2 turns RNU1-1 — a small nuclear RNA whose
  # copies are scattered along chr1 — into one 130 Mb "gene", after which every
  # CNV on the chromosome overlaps it. 120 symbols collapse past 3 Mb that way.
  # Transcripts of one real locus overlap each other and copies of a repeat family
  # do not, so merging on overlap separates them: 29,830 loci, the widest being
  # PTPRD at 2.30 Mb, which is genuinely that big.
  #
  # Coding is decided by cdsStart != cdsEnd rather than by an NM_ prefix. The two
  # agree on all 21,474 NR_ transcripts and disagree on 37 NM_ entries that carry
  # no CDS — and it is the presence of a coding sequence, not the accession
  # namespace, that section 3 is counting.
  GENE_KINDS = { true => "protein_coding", false => "non_coding" }.freeze

  # ENCODE's candidate cis-regulatory elements, converted from the bigBed UCSC
  # publishes (there is no table dump for this track). Already 0-based half-open.
  #
  # The `kind` is the element's own classification — PLS is a promoter-like
  # signature, pELS and dELS proximal and distal enhancer-like, and CTCF-only an
  # insulator — because a CNV removing a promoter and one removing a distal
  # enhancer are different findings, and collapsing them to "regulatory" would
  # lose the distinction the catalog exists to make.
  def encode_ccre_rows(io)
    io.each_line do |line|
      cols = line.chomp.split("\t")
      next if cols.size < 14

      yield [
        contig(cols[0]), cols[1].to_i, cols[2].to_i, cols[3],
        cols[10].to_s.strip.presence || "regulatory", nil,
        # `.compact`, not `.compact_blank`: the latter drops `false`, and "this
        # element is not CTCF-bound" is a fact rather than a blank. Losing it
        # would make every unbound element indistinguishable from one nobody
        # checked.
        { "ucsc_label" => cols[9], "z_score" => cols[11].to_f.round(3),
          "encode_label" => cols[12], "description" => cols[14],
          # CTCF binding rides in the label rather than its own column, and it is
          # the difference between an insulator and a plain enhancer.
          "ctcf_bound" => cols[9].to_s.include?("CTCF-bound") }.compact
      ]
    end
  end

  # phastCons conserved elements, 100-way vertebrate alignment. UCSC table dump:
  # bin, chrom, start, end, `lod=N`, score.
  #
  # Ten million intervals, and its own catalog rather than an addition to an
  # existing one for that reason: a source scanning this by default would slow
  # every CNV lookup for a signal only non-coding spans need. It is in
  # STRUCTURAL_OPTIONAL, not the default set.
  def phastcons_rows(io)
    io.each_line do |line|
      cols = line.chomp.split("\t")
      next if cols.size < 6

      start_pos = cols[2].to_i
      yield [
        contig(cols[1]), start_pos, cols[3].to_i,
        "phastCons_#{cols[1]}_#{start_pos}", "conserved_element", nil,
        { "lod" => cols[4].to_s[/\d+/]&.to_i, "score" => cols[5].to_i }.compact
      ]
    end
  end

  def refgene_rows(io)
    loci = Hash.new { |hash, key| hash[key] = [] }

    io.each_line do |line|
      next if line.start_with?("#")

      fields = line.chomp.split("\t")
      next unless fields.length >= 13

      chrom = contig(fields[2])
      tx = interval(fields[4], fields[5])
      next if chrom.nil? || tx.nil?

      cds = interval(fields[6], fields[7])
      loci[[ chrom, fields[12] ]] << {
        span: tx, strand: fields[3],
        # Exons clipped to the coding sequence. An intronic deletion inside a gene
        # and one that removes an exon are different findings, and section 1B —
        # "contains no known functionally important elements" — is the case that
        # needs the difference.
        cds_exons: cds ? clipped_exons(fields[9], fields[10], cds) : []
      }
    end

    loci.each do |(chrom, symbol), transcripts|
      cluster(transcripts).each do |group|
        span = [ group.map { |t| t[:span].first }.min, group.map { |t| t[:span].last }.max ]
        exons = merge_intervals(group.flat_map { |t| t[:cds_exons] })
        yield [
          chrom, span.first, span.last, symbol, GENE_KINDS.fetch(exons.any?), nil,
          {
            "transcripts" => group.length,
            "strand" => group.first[:strand],
            "cds_exons" => exons.map { |s, e| "#{s}-#{e}" }.join(",").presence
          }.compact
        ]
      end
    end
  end

  # Transcripts of one locus overlap; copies of a repeat family do not. No gap
  # tolerance, deliberately — any tolerance is a number with no biological
  # meaning, and plain overlap already separates every case in the file.
  def cluster(transcripts)
    transcripts.sort_by { |t| t[:span] }.each_with_object([]) do |t, groups|
      if groups.any? && t[:span].first <= groups.last.map { |g| g[:span].last }.max
        groups.last << t
      else
        groups << [ t ]
      end
    end
  end

  def clipped_exons(raw_starts, raw_ends, cds)
    starts = raw_starts.to_s.split(",")
    ends = raw_ends.to_s.split(",")
    starts.zip(ends).filter_map do |raw_start, raw_end|
      exon = interval(raw_start, raw_end)
      next if exon.nil?

      lower = [ exon.first, cds.first ].max
      upper = [ exon.last, cds.last ].min
      [ lower, upper ] if upper > lower
    end
  end

  def merge_intervals(intervals)
    intervals.sort.each_with_object([]) do |(start_pos, end_pos), merged|
      if merged.any? && start_pos <= merged.last.last
        merged.last[1] = [ merged.last.last, end_pos ].max
      else
        merged << [ start_pos, end_pos ]
      end
    end
  end

  # UCSC half-open, straight through — unlike the other parsers here, which
  # convert from 1-based sources. refGene is already BED-shaped.
  def interval(raw_start, raw_end)
    start_pos = Integer(raw_start.to_s, exception: false)
    end_pos = Integer(raw_end.to_s, exception: false)
    return nil if start_pos.nil? || end_pos.nil? || end_pos <= start_pos

    [ start_pos, end_pos ]
  end

  # dbVar nstd102 — ClinVar's structural variants, the affected-individual side.
  #
  # A VCF rather than a BED, so the interval is POS..END and the direction comes
  # from SVTYPE. INS/INV/BND are dropped: they are not copy-number changes, and a
  # deletion must never match a breakend on position alone.
  #
  # 91.4% of these records are IMPRECISE — most are array CGH calls whose true
  # breakpoints lie somewhere in a probe gap, and CIPOS/CIEND say how wide that
  # gap is. That has to reach the payload: 50% reciprocal overlap computed
  # against a boundary uncertain by tens of kilobases is a confident number
  # resting on an approximate one, and the scorer needs to be able to say so.
  def clinvar_sv_rows(io)
    io.each_line do |line|
      next if line.start_with?("#")

      fields = line.chomp.split("\t")
      next unless fields.length >= 8

      info = fields[7].split(";").map { |pair| pair.split("=", 2) }
                      .map { |pair| pair.length == 2 ? pair : [ pair.first, "true" ] }.to_h
      kind = SVTYPE_KINDS[info["SVTYPE"].to_s.strip.upcase]
      next if kind.nil?

      span = bounds(fields[1], info["END"])
      next if span.nil?

      yield [
        contig(fields[0]), span.first, span.last, fields[2], kind,
        # Clinical submissions, not a cohort: there is no frequency to state.
        nil,
        {
          "clnsig" => decode(info["CLNSIG"]),
          "clnacc" => decode(info["CLNACC"]),
          "source" => decode(info["clinical_source"]),
          "region" => info["REGIONID"],
          "svlen" => info["SVLEN"],
          "desc" => decode(info["DESC"]),
          "imprecise" => info.key?("IMPRECISE") || nil,
          "cipos" => info["CIPOS"],
          "ciend" => info["CIEND"]
        }.compact_blank
      ]
    end
  end

  # dbVar percent-encodes INFO values and quotes some of them, because the VCF
  # spec bans semicolons and spaces in that field.
  def decode(raw)
    return nil if raw.nil?

    CGI.unescape(raw.to_s.delete('"')).strip.presence
  end

  # DGV's curated gold-standard merge. The workflow reads this separately from
  # the raw calls and it stays separate here: a gold-standard match is a much
  # stronger benign statement than one supporting call in one study.
  #
  # outer_start/outer_end — the widest extent consistent with the merge. Taking
  # the inner bounds would understate the region and inflate reciprocal overlap
  # measured against it.
  def dgv_gold_rows(io)
    # The GFF3 carries three lines per gold-standard variant — the merged region
    # and its inner-rank components — and all three name the same outer bounds.
    # Emitting each would triple-count one piece of evidence.
    seen = Set.new

    io.each_line do |line|
      next if line.start_with?("#")

      fields = line.chomp.split("\t")
      next unless fields.length >= 9

      attrs = fields[8].split(";").map { |pair| pair.split("=", 2) }
                       .select { |pair| pair.length == 2 }.to_h
      kind = KINDS[attrs["variant_sub_type"].to_s.strip.downcase]
      next if kind.nil?
      next unless seen.add?(attrs["ID"])

      span = bounds(attrs["outer_start"] || fields[3], attrs["outer_end"] || fields[4])
      next if span.nil?

      yield [
        contig(fields[0]), span.first, span.last, attrs["ID"], kind,
        percent_as_fraction(attrs["Frequency"]),
        attrs.slice("num_variants", "num_studies", "num_samples", "Studies").compact_blank
      ]
    end
  end

  # DGV states gold-standard frequency as a percentage ("61.194%"). Every other
  # catalog here stores a fraction, and a column that means different things in
  # different files is a filter waiting to be written wrong.
  #
  # Not clamped. Two of the 37,852 records state more than 100% (gssvL6468 at
  # 106.452%, gssvL94186 at 103.308%) — DGV's own arithmetic, not ours, and both
  # read as "extremely common" at either value. Reporting 1.0 would be inventing
  # a number the source does not give.
  def percent_as_fraction(raw)
    value = Float(raw.to_s.delete("%"), exception: false)
    value && (value / 100.0).round(8)
  end

  # 1-based inclusive in, 0-based half-open out. nil for anything that does not
  # describe a real interval.
  def bounds(raw_start, raw_end)
    start_pos = Integer(raw_start.to_s, exception: false)
    end_pos = Integer(raw_end.to_s, exception: false)
    return nil if start_pos.nil? || end_pos.nil? || end_pos < start_pos || start_pos < 1

    [ start_pos - 1, end_pos ]
  end

  # Everything downstream speaks chr-prefixed GRCh38. An unrecognised contig is
  # dropped rather than guessed at: an unplaced scaffold has no business in an
  # overlap catalog.
  def contig(token) = Grch38Contigs.canonical_label(token.to_s.strip)

  # A missing source skips that catalog and nothing else.
  #
  # It used to abort. That was wrong in exactly the situation the task exists for:
  # the sources are not one dataset, they live on different hosts in different
  # amounts, and the first one absent took the other two down with it — including
  # `clinvar_sv`, which fetches its own 5 MB source and needs nothing local at all.
  # StructuralSource already reports a partial catalog set as usable and names what
  # is absent, so the builder had no business being stricter than the reader.
  #
  # `source` may be a path or a callable, resolved only after the skip and
  # up-to-date checks. Passing `fetch_nstd102` eagerly downloaded before either.
  def build!(name:, source:, &rows)
    return :filtered unless requested?(name)

    output = File.join(catalog_root, "structural", "#{name}.bed.bgz")
    if File.file?(output) && ENV["FORCE"].blank?
      puts format("%-20s up to date (FORCE=1 to rebuild)", name)
      return :current
    end

    path = source.respond_to?(:call) ? source.call : source
    unless path && File.file?(path)
      puts format("%-20s SKIPPED — no source at %s", name, path || "(could not be fetched)")
      return :missing
    end

    FileUtils.mkdir_p(File.dirname(output))
    started = Time.current
    written = write_sorted(path, output, &rows)
    index!(output)
    write_manifest!(name, path, output, written, started)

    puts format("%-20s %9d records  %6.1fs  %s", name, written,
                Time.current - started,
                ActiveSupport::NumberHelper.number_to_human_size(File.size(output)))
    :built
  end

  # CATALOGS=refgene_genes builds just that one. Useful on a host that has the
  # source for one catalog and not the others, which is the normal case.
  def requested?(name)
    wanted = ENV["CATALOGS"].to_s.split(",").map(&:strip).reject(&:empty?)
    wanted.empty? || wanted.include?(name)
  end

  def report!(results)
    missing = results.select { |_, status| status == :missing }.keys
    usable = results.values.count { |status| [ :built, :current ].include?(status) }

    if missing.any?
      puts
      puts "skipped for want of a source: #{missing.join(', ')}"
      puts "Each catalog is independent. StructuralSource annotates with the ones present and"
      puts "reports the rest absent, so a partial set is usable — copy a source in and re-run."
    end

    return unless usable.zero? && missing.any?

    # abort writes to stderr, which is unbuffered where puts is not, so without
    # this the summary above appears *after* the failure that summarises it.
    $stdout.flush
    abort "\nNo CNV catalog could be built or was already present on this host."
  end

  # Sorted on the way through rather than in memory: the full DGV call set is
  # 1.9 M rows, and tabix requires chrom-then-start order.
  def write_sorted(source, output, &rows)
    written = 0
    raw = "#{output}.tmp"

    IO.popen([ "sort", "-k1,1", "-k2,2n", "-S", "512M" ], "r+") do |sorter|
      drain = Thread.new { File.open(raw, "w") { |out| IO.copy_stream(sorter, out) } }
      open_text(source) do |io|
        rows.call(io) do |contig, start_pos, end_pos, id, kind, frequency, payload|
          next if contig.nil?

          sorter.puts([ contig, start_pos, end_pos, id, kind,
                       frequency || ".", payload.to_json ].join("\t"))
          written += 1
        end
      end
      sorter.close_write
      drain.join
    end

    # Resolved, not assumed on PATH. htslib lives in a conda env on these hosts:
    # an interactive shell has it, a deploy user's login shell does not, and the
    # failure is Errno::ENOENT after the sort has already run.
    system(HtslibTools.bgzip, "-f", "-c", raw, out: output, exception: true)
    File.delete(raw)
    written
  end

  def index!(output) = system(HtslibTools.tabix, "-f", "-p", "bed", output, exception: true)

  def write_manifest!(name, source, output, written, started)
    File.write("#{output}.manifest.json", JSON.pretty_generate(
      "source" => source,
      "source_size" => File.size(source),
      "output" => output,
      "output_size" => File.size(output),
      "output_sha256" => Digest::SHA256.file(output).hexdigest,
      "records" => written,
      "build" => "GRCh38",
      "build_seconds" => (Time.current - started).round(1),
      "built_by" => "rake annotations:build_structural",
      "created_at" => Time.current.utc.iso8601
    ))
  end

  # Fetched rather than assumed present: unlike every other source here it was
  # not part of the original download, and 5.4 MB is not worth a manual step.
  NSTD102_URL = "https://ftp.ncbi.nlm.nih.gov/pub/dbVar/data/Homo_sapiens/" \
                "by_study/vcf/nstd102.GRCh38.variant_call.vcf.gz".freeze

  # Returns nil rather than raising when the network is not there. A host with no
  # outbound access should skip this one catalog, not fail the whole build.
  def fetch_nstd102
    path = File.join(annotations_root, "dbvar", "nstd102.GRCh38.variant_call.vcf.gz")
    return path if File.file?(path)

    FileUtils.mkdir_p(File.dirname(path))
    puts "fetching #{NSTD102_URL}"
    # Downloaded to .part and moved, so an interrupted fetch cannot leave a
    # truncated file that the next run happily treats as complete.
    system("curl", "-fsSL", "-o", "#{path}.part", NSTD102_URL, exception: true)
    FileUtils.mv("#{path}.part", path)
    path
  rescue StandardError => e
    warn "  could not fetch nstd102: #{e.message}"
    FileUtils.rm_f("#{path}.part")
    nil
  end

  def open_text(path, &block)
    if path.end_with?(".gz", ".bgz")
      IO.popen([ "gzip", "-dc", path ], &block)
    else
      File.open(path, "r", &block)
    end
  end
end

namespace :annotations do
  desc "Build the CNV interval catalogs this repo owns. FORCE=1 to rebuild, CATALOGS=dgv_gold,clinvar_sv,refgene_genes to pick"
  task build_structural: :environment do
    require "json"
    require "digest"
    require "cgi"
    support = StructuralCatalogTaskSupport

    results = {}

    results["dgv_gold"] = support.build!(
      name: "dgv_gold",
      source: File.join(support.annotations_root, "dgv/DGV.GS.hg38.gff3")
    ) { |io, &emit| support.dgv_gold_rows(io, &emit) }

    results["clinvar_sv"] = support.build!(
      name: "clinvar_sv",
      source: -> { support.fetch_nstd102 }
    ) { |io, &emit| support.clinvar_sv_rows(io, &emit) }

    # E7's two: regulatory and conservation *context* rather than copy-number
    # calls. They share this directory because the question a CNV asks of them is
    # identical — what does this span cover — which StructuralSource already
    # answers by interval overlap.
    results["encode_ccre"] = support.build!(
      name: "encode_ccre",
      source: File.join(support.annotations_root, "ucsc_context/hg38/encodeCcreCombined.bed")
    ) { |io, &emit| support.encode_ccre_rows(io, &emit) }

    results["phastcons_elements"] = support.build!(
      name: "phastcons_elements",
      source: File.join(support.annotations_root, "ucsc_context/hg38/phastConsElements100way.txt.gz")
    ) { |io, &emit| support.phastcons_rows(io, &emit) }

    results["refgene_genes"] = support.build!(
      name: "refgene_genes",
      source: File.join(support.catalog_root, "annovar/humandb/hg38_refGeneWithVer.txt")
    ) { |io, &emit| support.refgene_rows(io, &emit) }

    support.report!(results)
  end
end
