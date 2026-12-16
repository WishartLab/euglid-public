require "json"

# One other-eukaryote result as the results page reads it.
#
# A result is the annotated VCF and Parquet tables beside it (docs/VARIANT_PIPELINE.md,
# "Non-human result artifacts"). Rails reads the manifest and the small summary files
# itself; everything that walks variants — table pages, a saved selection's counts,
# map glyphs and density, gene tracks, one variant's full record — is a query the
# bioservice on this host answers from the tables (BioServiceClient.eukaryote_result).
# Browser parameters choose a page, an ordinal or an allowlisted download, never a path.
#
# A result published before the tables (schema 1, JSON pages) is upgraded in place on
# the pipeline host the first time it is read (EukaryoteResultUpgradeJob); until then it
# answers Upgrading, which the page explains.
class EukaryoteVariantArtifacts
  class Unavailable < StandardError; end
  class Upgrading < Unavailable; end

  PAGE_SIZE = 100
  MAP_DEFAULT_MAX = 50_000
  MAP_GENES_MAX = 20_000
  IMPACTS = %w[HIGH MODERATE LOW MODIFIER].freeze
  UPGRADE_MESSAGE = "These results are being moved to a faster format. For a large file this takes a few minutes; " \
                    "reload the page shortly.".freeze

  def initialize(job, manifest_path: nil, selection: nil)
    @job = job
    @manifest_path = manifest_path || job.variant_manifest_path
    @selection = selection
  end

  def filters
    @selection ? @selection.query_filters : {}
  end

  def manifest
    @manifest ||= read(@manifest_path).tap do |value|
      raise Unavailable, "Unsupported result format" unless [ 1, 2 ].include?(value["schema_version"])
    end
  end

  # Called before a pipeline result or an upgrade is accepted: the files the page
  # and the bioservice read must all be there and inside this job's result directory.
  def validate_manifest!(path)
    @manifest_path = path
    @manifest = nil
    value = manifest
    raise Unavailable, "Result reference does not match submission" unless value.dig("reference", "bundle_digest") == @job.variant_reference_bundle&.digest
    raise Unavailable, "Result predates the result tables" unless value["schema_version"] == 2
    %w[vcf index density genes].each { |key| download(key) }
    if value.fetch("files").key?("genome_map")
      map = read(File.join(base, value.fetch("files").fetch("genome_map")))
      checked_path(File.join(base, value.fetch("files").fetch("reference_genes")))
      map.fetch("gene_pages").each { |entry| checked_path(File.join(base, entry.fetch("file"))) }
    end
    tables = value.fetch("tables")
    tables.fetch("parts").each_value { |names| names.each { |name| checked_path(File.join(base, name)) } }
    checked_path(File.join(base, tables.fetch("genes")))
    pages = Integer(value.fetch("pages"))
    total = Integer(value.fetch("total"))
    size = Integer(value.fetch("page_size"))
    raise Unavailable, "Invalid result counts" unless size == PAGE_SIZE && total >= 0 && pages == (total.to_f / size).ceil
    true
  rescue KeyError, TypeError
    raise Unavailable, "Result manifest is malformed"
  end

  def upgraded?
    manifest["schema_version"] == 2
  end

  # The run receipt and the counts the page shows, without server filesystem paths.
  # Under a saved selection the totals, counts and gene summary are the selection's.
  def public_manifest
    summary = filters.any? ? query("summary") : nil
    sanitized = sanitize(manifest.except("files", "checksums", "tables"))
    sanitized.merge!("filters" => @selection.filters) if @selection
    if summary
      sanitized.merge!("total" => summary.fetch("total"), "pages" => summary.fetch("pages"),
                       "counts" => summary.fetch("counts"))
    end
    sanitized.merge("map" => summary ? summary["map"] : map_summary, "upgrading" => !upgraded?,
                    "research_use_notice" => VariantResearchUse::EUKARYOTE)
  end

  def page(number)
    number = Integer(number.to_s, 10)
    raise ArgumentError, "Page is out of range" if number.negative?
    query("rows", page: number).fetch("variants")
  end

  def detail(ordinal)
    query("detail", ordinal: Integer(ordinal.to_s, 10))
  end

  # The page of this table a variant is on, or nil when the selection excludes it.
  def position(ordinal)
    query("position", ordinal: Integer(ordinal.to_s, 10))
  end

  def density
    return read(download("density")) if filters.empty?

    query("density")
  end

  def download(kind)
    raise ArgumentError, "Unknown download" unless %w[vcf index density genes manifest].include?(kind)
    return checked_path(@manifest_path) if kind == "manifest"
    checked_path(File.join(base, manifest.fetch("files").fetch(kind)))
  end

  # A saved selection's filtered VCF or its index, once EukaryoteVariantExportJob wrote it.
  def export(kind)
    raise ArgumentError, "Unknown download" unless %w[vcf index].include?(kind)
    raise Unavailable, "Prepare the filtered VCF first" unless @selection&.export_ready?
    checked_path(kind == "vcf" ? @selection.export_path : "#{@selection.export_path}.csi")
  end

  # Reference genes and variants in one contig interval, each capped at 2,000 and
  # reported as capped, so a partial map cannot look complete.
  def genome_map(contig: nil, start: nil, stop: nil)
    lengths = manifest.fetch("reference").fetch("contigs")
    contig = contig.presence
    raise ArgumentError, "Unknown contig" if contig && !lengths.key?(contig)
    raise ArgumentError, "Select a contig for a map region" if !contig && (start.present? || stop.present?)
    widest = contig ? Integer(lengths.fetch(contig)) : lengths.values.map { |length| Integer(length) }.max
    first = start.present? ? Integer(start.to_s, 10) : 1
    last = stop.present? ? Integer(stop.to_s, 10) : widest
    raise ArgumentError, "Invalid map region" unless first >= 1 && last >= first && last <= widest
    raise Unavailable, "This result predates genome maps. Submit the VCF again to generate its reference gene tracks." unless manifest.fetch("files")["genome_map"]
    query("region", region_contig: contig, region_start: (first if start.present?), region_end: (last if stop.present?))
  end

  # ---- CGView map endpoints -------------------------------------------------
  #
  # The genome map draws on the same VariantController/VariantOverlay stack as the
  # human results page, so these answer in the shapes that stack already reads: a
  # manifest with contigs and absolute offsets (GenomeCoordinateMap#manifest_fragment
  # for GRCh38), columnar glyphs, per-contig density bins, and a sparse gene track.

  def map_manifest
    index = map_index
    reference = manifest.fetch("reference")
    counts = filters.any? ? query("summary") : nil
    # The legend's counts leave its own tiers out, as the human map's class counts
    # do: a tier switched off still says what it holds, so it can be switched back on.
    tally_filters = filters.except("impacts")
    tally = if tally_filters == filters then counts
    elsif tally_filters.any? then query("summary", filters: tally_filters)
    end
    impacts = (tally ? tally.dig("counts", "impact") : manifest.dig("counts", "impact")) || {}
    genes = counts ? counts.fetch("map") : map_summary
    {
      reference: reference.fetch("assembly_accession"), upload_id: @job.job_id,
      organism: reference["organism"], annotation_release: reference["annotation_release"],
      genome_abs_length: genome_length, contigs: contig_lengths.map { |name, length| { name: name, length: length } },
      contig_abs_start: contig_offsets, contig_names: contig_names,
      total_variant_count: counts ? counts.fetch("total") : manifest.fetch("total"), samples: manifest.fetch("samples"),
      impacts: { order: IMPACTS, counts: IMPACTS.to_h { |impact| [ impact, impacts[impact] || 0 ] } },
      genes: { total: index.fetch("gene_count"), affected: genes.fetch("affected_genes"),
               unmapped: genes.fetch("unmapped_gene_annotations") },
      caps: { default_max: MAP_DEFAULT_MAX, genes_max: MAP_GENES_MAX }
    }
  rescue KeyError, TypeError
    raise Unavailable, "Genome map artifact is malformed"
  end

  # Columnar rather than an array of objects, as the human map answers. `bounds` is an
  # absolute interval that may span contigs.
  def map_columns(bounds: nil, limit: MAP_DEFAULT_MAX, impacts: nil)
    from, to = bounds
    query("map/variants", abs_start: from, abs_end: to, limit: limit, impacts: impacts)
  end

  def map_density(impacts: nil)
    query("map/density", impacts: impacts)
  end

  def map_genes(all: false)
    map_index
    query("map/genes", all_genes: all)
  end

  # Gene totals for the results header. Nil, not an error, for results that
  # predate genome maps: the table still stands without them.
  def map_summary
    index = map_index
    { "gene_count" => index.fetch("gene_count"), "affected_genes" => index.fetch("affected_gene_count"),
      "unmapped_gene_annotations" => index.fetch("unmapped_gene_annotations") }
  rescue Unavailable, KeyError, TypeError
    nil
  end

  # Queue the upgrade of a schema-1 result once, however many requests notice it.
  def request_upgrade!
    return if upgraded?

    EukaryoteResultUpgradeJob.enqueue_once(@job)
  end

  # Chromosome names for the results page's karyogram, from the bundle's NCBI
  # sequence report: a result names its contigs as the bundle's FASTA does
  # (NC_003070.9), a reader by chromosome (1). Only assembled molecules are named,
  # because only they are drawn as chromosomes; {} when the bundle is gone.
  def contig_names
    path = bundle_sequence_report
    return {} unless path

    contigs = manifest.dig("reference", "contigs") || {}
    File.foreach(path).each_with_object({}) do |line, names|
      next unless line.include?("assembled-molecule")

      item = JSON.parse(line)
      next unless item["role"] == "assembled-molecule"

      contig = item.values_at("refseqAccession", "genbankAccession", "sequenceName", "chrName").find { |name| contigs.key?(name) }
      label = item["chrName"].presence || item["sequenceName"].presence
      names[contig] = label if contig && label && label != "na"
    end
  rescue JSON::ParserError, SystemCallError
    {}
  end

  private

  def bundle_sequence_report
    manifest_path = @job.variant_reference_bundle&.manifest_path
    return nil if manifest_path.blank?

    path = File.join(File.dirname(manifest_path), "sequence_report.jsonl")
    File.file?(path) ? path : nil
  end

  def query(op, filters: self.filters, **params)
    raise Upgrading, UPGRADE_MESSAGE unless upgraded?

    BioServiceClient.eukaryote_result(op, @job, filters: filters, **params)
  rescue BioServiceClient::Unavailable
    raise Unavailable, "The variant service is not answering right now. Try again in a minute."
  rescue BioServiceClient::Error => error
    raise ArgumentError, (error.detail || "Invalid request") if error.status == 400 || error.status == 422
    raise Unavailable, (error.detail.presence || "Result artifacts are unavailable") if error.status == 409
    raise
  end

  def map_index
    file = manifest.fetch("files")["genome_map"]
    raise Unavailable, "This result predates genome maps. Submit the VCF again to generate its reference gene tracks." unless file
    @map_index ||= read(File.join(base, file)).tap do |index|
      raise Unavailable, "Unsupported genome map format" unless [ 1, 2 ].include?(index["schema_version"])
    end
  end

  # Bundle order, as the manifest records it: JSON object order survives parsing.
  def contig_lengths
    manifest.fetch("reference").fetch("contigs")
  end

  def contig_offsets
    @contig_offsets ||= begin
      offset = 1
      contig_lengths.to_h do |name, length|
        start = offset
        offset += Integer(length)
        [ name, start ]
      end
    end
  end

  def genome_length
    contig_lengths.values.sum { |length| Integer(length) }
  end

  def base
    File.dirname(checked_path(@manifest_path))
  end

  def checked_path(path)
    raise Unavailable, "Result artifacts are unavailable" if path.blank? || @job.genome_file_path.blank?
    root = Pathname.new(File.dirname(JobArtifacts.locate(@job.genome_file_path, @job))).realpath
    raise Unavailable, "Invalid result directory" unless root.basename.to_s == @job.job_id
    candidate = Pathname.new(path).realpath
    raise Unavailable, "Invalid result artifact" unless candidate.to_s.start_with?("#{root}/eukaryote/") && candidate.file?
    candidate.to_s
  rescue Errno::ENOENT, Errno::EACCES
    raise Unavailable, "Result artifacts are missing or unreadable"
  end

  def read(path)
    JSON.parse(File.read(checked_path(path)))
  rescue JSON::ParserError, KeyError, TypeError
    raise Unavailable, "Result artifact is malformed"
  end

  def sanitize(value)
    case value
    when Hash then value.transform_values { |child| sanitize(child) }
    when Array then value.map { |child| sanitize(child) }
    when String then value.start_with?("/") ? File.basename(value) : value
    else value
    end
  end
end
