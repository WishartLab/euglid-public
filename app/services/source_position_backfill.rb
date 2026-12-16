# Gives a run lifted from GRCh37 the GRCh37 position of each call, which the
# read view needs to open the submitter's reads (VARIANT_PIPELINE.md §9br).
#
# BCFtools/liftover has written INFO/SRC_CHROM and SRC_POS only since 7 December
# 2026 (b2711c7), so a run lifted before then holds no trace of where its calls
# sat in GRCh37, and the read view says it cannot place the reads. Ingesting the
# file again would take hours. This repeats only the normalization, which is
# where the liftover happens: the job's own GRCh37 file and companions go through
# the same VcfNormalizer the ingest used, each normalized record is keyed as the
# ingest keys it (Allele.canonical_hash, VcfTableIngester.variant_end), and the
# two tags are copied onto the run's matching rows in run_variants.extra, where
# an ingest keeps every INFO key. Nothing else on the run changes.
#
# scope "candidates" (the default) fills the surfaced rows, the ones the results
# page lists; "all" fills every row, which on a 6.8M-record trio rewrites every
# row. The normalized copy goes in uploads/<job>/source-positions and is deleted
# afterwards unless keep: true. The `_source_positions` receipt records what was
# done.
class SourcePositionBackfill
  class Error < StandardError; end

  Result = Data.define(:run_id, :scope, :rows_in_scope, :rows_filled, :records_with_position, :seconds, :skipped)

  SCOPES = %w[candidates all].freeze
  WORK_DIR = "source-positions".freeze
  RECEIPT = "_source_positions".freeze
  # Contig names and positions as BCFtools writes them; anything else is skipped
  # rather than copied into a row.
  CONTIG = /\A[A-Za-z0-9_.]+\z/
  POSITION = /\A\d+\z/

  def initialize(run, scope: "candidates", source: nil, force: false, keep: false)
    raise Error, "SCOPE must be one of #{SCOPES.join(', ')}" unless SCOPES.include?(scope)

    @run = run
    @job = run.job
    @scope = scope
    @source = source.presence
    @force = force
    @keep = keep
  end

  def run!
    started = Process.clock_gettime(Process::CLOCK_MONOTONIC)
    if (reason = skip_reason)
      return Result.new(run_id: @run.id, scope: @scope, rows_in_scope: nil, rows_filled: 0,
                        records_with_position: 0, seconds: 0.0, skipped: reason)
    end

    source = source_path
    work_dir = JobArtifacts.uploads_root.join(@job.job_id, WORK_DIR)
    FileUtils.mkdir_p(work_dir)
    begin
      normalized = normalize(source, work_dir.to_s)
      records, filled, in_scope = fill!(normalized.path)
      seconds = (Process.clock_gettime(Process::CLOCK_MONOTONIC) - started).round(1)
      record_receipt!(source, normalized, records, filled, in_scope, seconds)
      Result.new(run_id: @run.id, scope: @scope, rows_in_scope: in_scope, rows_filled: filled,
                 records_with_position: records, seconds: seconds, skipped: nil)
    ensure
      FileUtils.rm_rf(work_dir) unless @keep
    end
  end

  private

  def connection = ActiveRecord::Base.connection

  # Why this run needs nothing, or nil. A run lifted after the change kept the
  # tags at ingest; one already filled at this scope (or at "all") is done.
  def skip_reason
    return nil if @force

    done = @run.tool_versions.to_h[RECEIPT].to_h
    if done["status"] == "complete" && (done["scope"] == "all" || done["scope"] == @scope)
      return "already filled (#{done['scope']})"
    end

    inputs = @run.tool_versions.to_h.dig("_liftover", "inputs").to_h.values
    if inputs.any? && inputs.all? { |input| Array(input["source_position_tags"]).any? }
      return "kept at ingest"
    end

    nil
  end

  # The submitter's GRCh37 file. The ingest pointed genome_file_path at its
  # normalized copy, so the original is found where the upload left it: a web
  # upload saves variants.vcf.gz, `rake variants:ingest` and scripted jobs keep
  # the file's own name.
  def source_path
    unless @run.tool_versions.to_h.dig("_liftover", "source_build") == "GRCh37"
      raise Error, "run #{@run.id} was not lifted from GRCh37, so its rows are already where its reads are"
    end
    if Array(@job.source_files).any?
      raise Error, "run #{@run.id} merged separately-called files; only a single uploaded file can be lifted again"
    end
    return checked(@source) if @source

    dir = JobArtifacts.uploads_root.join(@job.job_id)
    name = @job.genome_filename.to_s
    candidates = [ "variants.vcf.gz", File.basename(name), name.split(" ").last ].compact_blank.uniq
    found = candidates.map { |candidate| dir.join(candidate).to_s }
                      .find { |path| path != @job.genome_file_path.to_s && File.file?(path) }
    found or raise Error, "no GRCh37 file for run #{@run.id} in #{dir} (looked for #{candidates.join(', ')}); " \
                          "give SOURCE=<path>"
  end

  def checked(path)
    File.file?(path) ? path : raise(Error, "SOURCE #{path} is not a file")
  end

  def normalize(source, work_dir)
    structural = Array(@job.structural_files).map { |file| file["path"].to_s }
    mitochondrial = @job.try(:mitochondrial_file).to_h["path"].presence
    [ *structural, *mitochondrial ].each do |path|
      raise Error, "companion file missing: #{path}" unless File.file?(path)
    end

    result = VcfNormalizer.prepare!(source: source, work_dir: work_dir, source_build: "GRCh37",
                                    structural_paths: structural, mitochondrial_path: mitochondrial)
    tags = result.liftover.to_h.fetch("inputs", {}).values.flat_map { |input| Array(input["source_position_tags"]) }
    unless tags.include?("SRC_POS")
      raise Error, "the pipeline host's liftover did not keep GRCh37 positions (it needs b2711c7 or later)"
    end
    result
  end

  # Streams the normalized records' keys and GRCh37 positions into a temporary
  # table and copies them onto the run's rows in scope. Returns the records that
  # carried a position, the rows filled and the rows in scope.
  def fill!(path)
    in_scope = scoped_rows.count
    wanted = @scope == "candidates" ? Set.new(scoped_rows.joins(:allele).pluck("alleles.allele_hash")) : nil
    records = 0
    filled = 0

    connection.transaction do
      # Dropped at commit, but a caller's own transaction (or a spec's) can
      # outlive this one.
      connection.execute("DROP TABLE IF EXISTS pg_temp.source_positions")
      connection.execute(<<~SQL.squish)
        CREATE TEMP TABLE source_positions (allele_hash text NOT NULL, src_chrom text NOT NULL,
                                            src_pos text NOT NULL) ON COMMIT DROP
      SQL
      raw = connection.raw_connection
      raw.copy_data("COPY source_positions (allele_hash, src_chrom, src_pos) FROM STDIN") do
        each_position(path) do |hash, chrom, pos|
          records += 1
          raw.put_copy_data("#{hash}\t#{chrom}\t#{pos}\n") if wanted.nil? || wanted.include?(hash)
        end
      end
      connection.execute("CREATE INDEX ON source_positions (allele_hash)")
      connection.execute("ANALYZE source_positions")

      filled = connection.update(ApplicationRecord.sanitize_sql_array([ <<~SQL.squish, @run.id ]))
        UPDATE run_variants rv
           SET extra = rv.extra || jsonb_build_object('SRC_CHROM', sp.src_chrom, 'SRC_POS', sp.src_pos)
          FROM alleles a
          JOIN (SELECT DISTINCT ON (allele_hash) allele_hash, src_chrom, src_pos
                  FROM source_positions ORDER BY allele_hash) sp ON sp.allele_hash = a.allele_hash
         WHERE rv.analysis_run_id = ? AND a.id = rv.allele_id
               #{'AND rv.first_pass_ordinal IS NOT NULL' if @scope == 'candidates'}
      SQL
    end

    [ records, filled, in_scope ]
  end

  def scoped_rows
    rows = RunVariant.where(analysis_run_id: @run.id)
    @scope == "candidates" ? rows.surfaced : rows
  end

  # Each normalized record that carries a GRCh37 position, as [allele hash,
  # contig, position]: the hash computed as VcfTableIngester#parse_row computes it.
  def each_position(path)
    io = IO.popen([ "gzip", "-dc", path ])
    read_to_end = false
    io.each_line do |line|
      next if line.start_with?("#")

      chrom, pos, _id, ref, alt_field, _qual, _filter, info = line.chomp.split("\t", 9)
      info = info.to_s
      src_chrom = info[/(?:\A|;)SRC_CHROM=([^;]+)/, 1]
      src_pos = info[/(?:\A|;)SRC_POS=([^;]+)/, 1]
      next unless src_chrom&.match?(CONTIG) && src_pos&.match?(POSITION)

      accession = Grch38Contigs.accession_for(chrom)
      position = Integer(pos, exception: false)
      next if accession.nil? || position.nil? || ref.to_s.empty?

      end_value = { "END" => info[/(?:\A|;)END=([^;]+)/, 1] }
      (alt_field.to_s.split(",") - Allele::GVCF_PLACEHOLDER_ALTS).each do |alt|
        hash = Allele.canonical_hash(
          assembly_accession: @run.assembly_accession, chromosome_accession: accession, pos: position,
          ref: ref, alt: alt, end_pos: VcfTableIngester.variant_end(position, ref, alt, end_value)
        )
        yield hash, src_chrom, src_pos
      end
    end
    read_to_end = true
  ensure
    io&.close
    raise Error, "could not read #{path} to the end" if read_to_end && !$?.success?
  end

  def record_receipt!(source, normalized, records, filled, in_scope, seconds)
    versions = @run.tool_versions.to_h
    versions[RECEIPT] = {
      "status" => "complete", "scope" => @scope, "source" => File.basename(source),
      "records_with_position" => records, "rows_in_scope" => in_scope, "rows_filled" => filled,
      "tags" => %w[SRC_CHROM SRC_POS], "bcftools" => normalized.receipt.to_h["bcftools"],
      "seconds" => seconds, "completed_at" => Time.current.utc.iso8601
    }.compact
    @run.update!(tool_versions: versions)
  end
end
