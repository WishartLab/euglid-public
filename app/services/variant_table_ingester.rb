# Shared machinery for streaming a variant file into the canonical schema. Two
# subclasses fill the SAME tables from different producers:
#   AnnotatedTableIngester  external annotated table (TCAG TSV)  -> Producer B
#   VcfTableIngester        a plain/normalized VCF               -> Producer A (genotype-level)
#
# The base owns: correct streaming (crucially, full bgzip reads — see open_lines),
# the batched allele-upsert + child-insert flush, value casting, variant
# classification, and the run counters. Subclasses own header parsing, run/sample
# creation, and turning one data row into a record.
require "set"
require "zlib"

class VariantTableIngester
  class Error < StandardError; end
  class UnrecognizedFormat < Error; end

  BATCH_SIZE = 2_000

  # Worker processes for an ingest whose producer can route its lines (see
  # #worker_for). Parsing a record and encoding its rows for COPY is Ruby, and was
  # 70% of a whole-genome trio's ingest on production (2026-10-30); one process
  # can use one of the host's cores. `1` turns it off.
  WORKERS = Integer(ENV.fetch("VARIANT_INGEST_WORKERS", 4)).clamp(1, 8)
  NULLISH = [ "", ".", "NA", "N/A", "None", "null", "nan" ].to_set.freeze

  def initialize(job, assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION, source_key: nil,
                 max_records: nil, sample_roles: {}, pedigree: nil, joint_called: :unset,
                 normalization_status: nil, reference_fasta_md5: nil, tool_versions: {},
                 workers: WORKERS)
    @job = job
    @workers = workers
    @assembly = assembly_accession
    @source_key = source_key
    @max_records = max_records            # cap for tests/smoke runs; nil = whole file
    @sample_roles = (sample_roles || {}).transform_keys(&:to_s)  # {sample_name => role}, caller override
    # F12. {sample_name => {pedigree_role:, family_id:, sex:, affected:}} from a PED
    # file. Roles here lose to an explicit ROLES= override, which is the narrower
    # and more deliberate statement.
    @pedigree = (pedigree || {}).transform_keys(&:to_s)
    @joint_called_opt = joint_called      # :unset = infer; else forced (false for merged per-sample files)
    @normalization_status = normalization_status
    @reference_fasta_md5 = reference_fasta_md5
    @initial_tool_versions = tool_versions || {}
    @records_in = 0
    @records_loaded = 0
    @records_rejected = 0
    # What a producer did to the rows on the way in that a reader should know
    # about, summed across the worker processes into the _ingest receipt.
    @counters = Hash.new(0)
  end

  # Template. Subclasses implement read_header_and_prepare! (consumes header lines
  # from @io, sets @run + @sample_id_by_ordinal + any plan) and parse_row(cols),
  # which returns an ARRAY of records (empty = row rejected; more than one =
  # multi-allelic split). One input line can therefore yield several loaded rows.
  def ingest!
    open_lines do |io|
      @io = io
      read_header_and_prepare!
      parallel? ? ingest_parallel! : ingest_serial!
      finalize!
    end
    @run
  end

  private

  def ingest_serial!
    batch = []
    each_record_line { |line| consume(line, batch) }
    flush(batch)
  end

  # The data lines this ingest is to load, counted and capped here, in the
  # process reading the file.
  def each_record_line
    while (line = @io.gets)
      line = line.chomp
      next if line.empty?
      if @max_records && @records_in >= @max_records
        @stopped_early = true
        break
      end
      @records_in += 1
      yield line
    end
  end

  def consume(line, batch)
    recs = parse_row(split_row(line))
    if recs.empty?
      @records_rejected += 1
      return
    end
    recs.each { |r| batch << r }
    flush(batch) if batch.size >= BATCH_SIZE
  end

  # --- Parallel ingest ---------------------------------------------------------
  #
  # This process reads the file and hands each line to one of @workers forked
  # processes, which parse, flush and COPY over their own database connections.
  # The run, its samples and the inheritance plan exist before the fork, so every
  # worker writes into the same run with the same sample ids.
  #
  # #worker_for has to send every repeat of an allele to the same worker, because
  # seen_allele! is per process and the rows are COPYed with no conflict clause.
  #
  # Not inside a transaction: the workers' connections cannot join it, so a caller
  # that wraps the ingest in one (every transactional spec) gets the serial path.
  Worker = Struct.new(:pid, :lines, :report)

  # Lines are written to a worker in chunks of this size, and its pipe widened to
  # PIPE_BYTES, so the reader is rarely blocked on one worker while others idle.
  CHUNK_BYTES = 64 * 1024
  PIPE_BYTES = 1024 * 1024
  F_SETPIPE_SZ = 1031

  def parallel?
    @workers > 1 && respond_to?(:worker_for, true) &&
      !ActiveRecord::Base.connection.transaction_open?
  end

  def ingest_parallel!
    now               # one created_at for every worker's rows
    inheritance_plan  # resolved once, here, and inherited
    channels = Array.new(@workers) { open_channel }
    workers = []
    channels.each_with_index do |channel, index|
      pid = Process.fork { work(channels, index) }
      workers << Worker.new(pid, channel[:lines][1], channel[:report][0])
    end
    channels.each { |channel| channel[:lines][0].close; channel[:report][1].close }
    workers.each { |worker| widen(worker.lines) }

    begin
      dispatch(workers)
    rescue Errno::EPIPE
      nil # a worker died; collect says which and why
    ensure
      # Always, or a worker still waiting for lines would never see the end and
      # collect would wait on it forever.
      workers.each { |worker| worker.lines.close unless worker.lines.closed? }
    end
    collect(workers)
  ensure
    Array(workers).each { |worker| abandon(worker) }
    Array(channels).each { |channel| channel.values.flatten.each { |io| io.close unless io.closed? } }
  end

  # The report pipe is binary: it carries Marshal bytes, and a pipe opened under
  # Rails' UTF-8 default encoding transcodes what is written to it, which raised
  # on the first count large enough to need a byte above 127 (on production,
  # every worker of a 400,000-record test, after loading its share).
  def open_channel
    { lines: IO.pipe, report: IO.pipe.each(&:binmode) }
  end

  # Only for a worker collect never waited on: the ingest is failing on its way out.
  def abandon(worker)
    return unless worker.pid

    begin
      Process.kill("TERM", worker.pid)
      Process.wait(worker.pid)
    rescue Errno::ESRCH, Errno::ECHILD
      nil
    end
  end

  def dispatch(workers)
    buffers = Array.new(workers.size) { +"" }
    each_record_line do |line|
      index = worker_for(line) % workers.size
      (buffers[index] << line) << "\n"
      next if buffers[index].bytesize < CHUNK_BYTES

      workers[index].lines.write(buffers[index])
      buffers[index].clear
    end
    buffers.each_with_index { |buffer, index| workers[index].lines.write(buffer) unless buffer.empty? }
  end

  # Waits for every worker, then sums what they loaded. Any failure fails the
  # ingest with the worker's own error, never a partial run marked complete.
  def collect(workers)
    outcomes = workers.map do |worker|
      report = worker.report.read
      worker.report.close
      status = Process.wait2(worker.pid).last
      worker.pid = nil
      outcome = report.empty? ? {} : Marshal.load(report) # rubocop:disable Security/MarshalLoad -- our own child's pipe
      outcome.merge("status" => status)
    end

    failed = outcomes.each_with_index.reject { |outcome, _| outcome["status"].success? && !outcome.key?("error") }
    if failed.any?
      reasons = failed.map do |outcome, index|
        "worker #{index}: #{outcome['error'] || "exited with #{outcome['status'].inspect}"}"
      end
      raise Error, "ingest failed in #{failed.size} of #{workers.size} workers after #{@records_in} records: " \
                   "#{reasons.join('; ')}"
    end

    @records_loaded = outcomes.sum { |outcome| outcome["loaded"] }
    @records_rejected = outcomes.sum { |outcome| outcome["rejected"] }
    outcomes.each { |outcome| (outcome["counters"] || {}).each { |key, count| @counters[key] += count } }
    return unless inheritance_plan

    @inheritance_tally = outcomes.each_with_object(Hash.new(0)) do |outcome, tally|
      outcome["inheritance"].each { |label, count| tally[label] += count }
    end
  end

  # In the child. Never returns: exit! skips the parent's at_exit hooks (Sidekiq's
  # among them), which must not run twice.
  def work(channels, index)
    status = 1
    begin
      release_inherited_input
      channels.each_with_index do |channel, other|
        channel[:lines][1].close
        channel[:report][0].close
        next if other == index

        channel[:lines][0].close
        channel[:report][1].close
      end
      lines = channels[index][:lines][0]
      report = channels[index][:report][1]

      batch = []
      while (line = lines.gets)
        consume(line.chomp, batch)
      end
      flush(batch)
      report.write(Marshal.dump("loaded" => @records_loaded, "rejected" => @records_rejected,
                                "inheritance" => (@inheritance_tally || {}).to_h,
                                "counters" => @counters.to_h))
      status = 0
    rescue StandardError => e
      report&.write(Marshal.dump("error" => "#{e.class}: #{e.message}"))
    ensure
      exit!(status)
    end
  end

  # The decompressor's pipe belongs to the parent. Closing it through a fresh IO
  # releases the descriptor without the wait IO.popen#close would do for a
  # process that is not this one's child.
  def release_inherited_input
    IO.for_fd(@io.fileno, autoclose: true).close
  rescue StandardError
    nil
  end

  def widen(io)
    io.fcntl(F_SETPIPE_SZ, PIPE_BYTES)
  rescue StandardError
    nil # Linux-only; a default pipe still works, with more waiting
  end

  # Yields an IO of decompressed lines. For gzip/bgzip we stream `gzip -dc`: a
  # bgzip file is many concatenated gzip members, and Zlib::GzipReader stops after
  # the first ~64 KB block — it would silently truncate a multi-million-line VCF to
  # a few hundred rows. `gzip -dc` concatenates every member, and its exit status is
  # checked so a corrupt/truncated stream fails the run rather than half-loading it.
  def open_lines(&block)
    path = @job.genome_file_path.to_s
    raise Error, "upload file missing: #{path}" unless File.exist?(path)

    if path.end_with?(".gz", ".gzip", ".bgz")
      io = IO.popen([ "gzip", "-dc", path ])
      begin
        result = block.call(io)
      rescue
        io.close                                   # propagate the real error, unmasked
        raise
      end
      io.close
      # A genuine decompression error exits non-zero with a NUMERIC status. Stopping
      # early (max_records, or any early break) closes our read end and gzip dies of
      # SIGPIPE (exitstatus nil, termsig set) — expected, not a failure.
      status = $?
      if status.exitstatus && !status.success?
        raise Error, "decompression failed (gzip exit #{status.exitstatus}) for #{File.basename(path)}"
      end
      # A decompressor killed before the end of the file closes the pipe, and `gets`
      # returns nil there exactly as at the end of the file. A deploy's restart does
      # that: GIAB's Han trio (29 October) was marked loaded at 1,243,645 of its 7
      # million records, and the retried job annotated the half it had. Only an
      # early stop of our own leaves gzip dead of a signal legitimately.
      if status.signaled? && !@stopped_early
        raise Error, "decompression of #{File.basename(path)} was interrupted (signal #{status.termsig}) " \
                     "after #{@records_in} records, so the file was not read to its end"
      end
      result
    else
      File.open(path, "r", &block)
    end
  end

  def split_row(line)
    line.split("\t", -1)
  end

  # --- Batch flush (identical for both producers) ------------------------------
  #
  # A record is { allele_hash:, allele:, run_variant:, annotation:, calls: }.
  # Alleles are global (deduped by hash); children are per-run.
  def flush(batch)
    return if batch.empty?

    allele_rows = batch.map { |r| r[:allele] }.uniq { |a| a[:allele_hash] }
    id_by_hash = known_alleles(allele_rows)
    fresh = allele_rows.reject { |a| id_by_hash.key?(a[:allele_hash]) }
    if fresh.any?
      # ON CONFLICT still: alleles are global, and another run may be writing the
      # same one at this moment.
      BulkCopy.insert_all(Allele, fresh, unique_by: :allele_hash)
      id_by_hash.merge!(Allele.where(allele_hash: fresh.map { |a| a[:allele_hash] }).pluck(:allele_hash, :id).to_h)
    end

    run_variant_rows = []
    annotation_rows  = []
    call_rows        = []

    batch.each do |rec|
      allele_id = id_by_hash[rec[:allele_hash]]
      next unless allele_id
      # A repeated allele is collapsed across the whole run, not just this batch:
      # its rows are COPYed with no conflict clause, and on the Han trio the same
      # allele already recurred across a batch boundary in the first 4,000 records.
      next unless seen_allele!(allele_id)

      run_variant = rec[:run_variant].merge(analysis_run_id: @run.id, allele_id: allele_id)
      run_variant[:inheritance] = inherit(rec) if inheritance_plan
      run_variant_rows << run_variant

      if rec[:annotation]&.any?
        annotation_rows << {
          allele_id: allele_id, analysis_run_id: @run.id, source_key: @source_key,
          match_method: AlleleAnnotation::MATCH_INGEST, payload: rec[:annotation],
          created_at: now, updated_at: now
        }
      end

      Array(rec[:calls]).each do |c|
        sample_id = @sample_id_by_ordinal[c[:ordinal]]
        next unless sample_id
        call_rows << {
          analysis_run_id: @run.id, sample_id: sample_id, allele_id: allele_id,
          genotype: c[:genotype], zygosity: c[:zygosity], phased: c[:phased],
          depth: c[:depth], genotype_quality: c[:genotype_quality],
          allele_depth_ref: c[:allele_depth_ref], allele_depth_alt: c[:allele_depth_alt],
          vaf: c[:vaf], phred_likelihoods: c[:phred_likelihoods], phase_set: c[:phase_set],
          format_fields: c[:format_fields] || {}
        }
      end
    end

    run_variant_rows = align_keys(run_variant_rows)

    # COPY rather than insert_all (F15), and straight into the tables: the run was
    # created by this ingest and seen_allele! has dropped every repeat, so nothing
    # here can conflict. The annotation rows keep insert_all: they arrive only on
    # the annotated-table path, they are a fraction of the volume, and their
    # conflict target is an index name rather than a column list.
    BulkCopy.copy!(RunVariant, run_variant_rows)
    AlleleAnnotation.insert_all(annotation_rows, unique_by: "idx_allele_annotations_unique") if annotation_rows.any?
    BulkCopy.copy!(VariantCall, call_rows)

    @records_loaded += run_variant_rows.size
    batch.clear
  end

  # Inheritance, labelled here rather than by a second pass over the loaded run.
  # The record already holds every sample's call, so the truth tables read the
  # values about to be written, which are what InheritanceDeriver would read back.
  # nil for a design with no inheritance (singleton, cohort) or a family missing a
  # sample; then no run_variants row carries the key and the job derives as before.
  def inheritance_plan
    return @inheritance_plan if defined?(@inheritance_plan)

    @inheritance_deriver = InheritanceDeriver.new(@run)
    @inheritance_plan = @inheritance_deriver.plan
  end

  def inherit(rec)
    wanted = inheritance_plan.sample_ids
    calls = Array(rec[:calls]).each_with_object({}) do |c, out|
      sample_id = @sample_id_by_ordinal[c[:ordinal]]
      next unless sample_id && wanted.include?(sample_id)

      out[sample_id] = InheritanceDeriver::Call.new(c[:zygosity], c[:depth], c[:genotype_quality],
                                                    c.dig(:format_fields, "EUGLID_REF") == 1)
    end
    label = @inheritance_deriver.label(inheritance_plan, calls, rec[:allele][:chrom_label])
    (@inheritance_tally ||= Hash.new(0))[label] += 1 if label
    label
  end

  # Wider than any WGS batch needs: 2,000 records of a 7-million-variant trio span
  # about a megabase. A batch that spans more (an exome, an unsorted file) is
  # looked up by hash instead.
  KNOWN_ALLELE_WINDOW = 10_000_000

  # The ids of the batch's alleles that already exist, found by POSITION.
  #
  # The hash index has no locality: the hash is random, so 2,000 consecutive VCF
  # records touch 2,000 scattered index pages. On production (2026-10-30) a cold
  # batch cost 1,051 page reads and 150 ms by hash, and 118 reads and 6 ms by
  # position, because the records arrive sorted and the position index keeps
  # neighbours together. The INSERT … ON CONFLICT that used to find them paid the
  # same scattered reads: 12.5 s of every 100,000 records of the Han trio.
  def known_alleles(allele_rows)
    allele_rows.group_by { |a| [ a[:assembly_accession], a[:chromosome_accession] ] }
               .each_with_object({}) do |((assembly, accession), rows), found|
      wanted = rows.to_set { |a| a[:allele_hash] }
      positions = rows.map { |a| a[:pos] }
      scope = Allele.where(assembly_accession: assembly, chromosome_accession: accession)
      scope = if positions.max - positions.min <= KNOWN_ALLELE_WINDOW
                scope.where(pos: positions.uniq)
      else
                scope.where(allele_hash: wanted.to_a)
      end
      scope.pluck(:allele_hash, :id).each { |hash, id| found[hash] = id if wanted.include?(hash) }
    end
  end

  # True the first time this run meets an allele. A bitmap over allele ids, not a
  # Set: a whole-genome trio meets 7 million, which a Set holds in hundreds of
  # megabytes and a bitmap in one megabyte per 8 million allele ids.
  def seen_allele!(allele_id)
    @seen_alleles ||= String.new(capacity: 1 << 20, encoding: Encoding::BINARY)
    byte = allele_id >> 3
    if byte >= @seen_alleles.bytesize
      @seen_alleles << ("\0".b * (byte - @seen_alleles.bytesize + (1 << 20)))
    end
    bit = 1 << (allele_id & 7)
    current = @seen_alleles.getbyte(byte)
    return false if current.anybits?(bit)

    @seen_alleles.setbyte(byte, current | bit)
    true
  end

  # `insert_all` requires every hash in the batch to carry the same keys, and one
  # producer builds each row from what that record happens to hold. A caller that
  # emits VQSLOD on some sites and not others is enough to make the sets differ,
  # and the failure arrives as an ArgumentError partway through a run — after the
  # alleles for that batch are already written.
  #
  # `VcfTableIngester` no longer produces varying keys; this stays because the
  # cost of being wrong is losing hours of a whole-genome ingest to a caller
  # nobody tested against, and the correct filler is unambiguous. A key a row does
  # not carry means that row has no value for that column, which is what NULL
  # means — so the union is completed rather than the ingest abandoned.
  def align_keys(rows)
    return rows if rows.size < 2
    keys = rows.reduce(Set.new) { |set, row| set.merge(row.keys) }
    return rows if rows.all? { |row| row.size == keys.size }

    blank = keys.index_with(nil)
    rows.map { |row| blank.merge(row) }
  end

  def finalize!
    versions = @run.tool_versions.deep_dup
    versions["_ingest"] = {
      "status" => "complete",
      "completed_at" => Time.current.utc.iso8601,
      "records_in" => @records_in,
      "records_loaded" => @records_loaded,
      "records_rejected" => @records_rejected
    }
    # Present only when the ingest labelled the run, which is what tells
    # InheritanceDeriver.ensure! it need not.
    versions["_ingest"]["inheritance"] = (@inheritance_tally || {}).to_h if inheritance_plan
    versions["_ingest"]["counts"] = @counters.to_h if @counters.any?
    @run.update!(
      records_in: @records_in,
      records_loaded: @records_loaded,
      records_rejected: @records_rejected,
      tool_versions: versions
    )
    refresh_statistics!
  end

  # Tables a run bulk-loads into, in the order the planner most needs them.
  ANALYZED_TABLES = %w[alleles run_variants variant_calls allele_annotations].freeze

  # Autovacuum will not do this, and that is the whole problem.
  #
  # It analyzes at roughly 10% of a table's rows changed. A 29,000-variant run
  # adds 0.18% to a variant_calls holding 16 million, so after the first large
  # run every later one plans against statistics that predate it — the planner
  # believes the new analysis_run_id matches about one row.
  #
  # What that costs is not subtle. CompoundHetDeriver's candidate query took
  # **twenty minutes** on a 29,000-variant run: the planner put allele_annotations
  # on the inner side of a nested loop and rescanned the run's 29,337 annotation
  # rows once per outer row. One ANALYZE later, the same query on the same data
  # ran in 0.2 seconds.
  #
  # Cheap enough not to think about — the four together take about two seconds
  # against tables of this size — and it runs once per ingest, not per query.
  def refresh_statistics!
    ANALYZED_TABLES.each do |table|
      @run.class.connection.execute("ANALYZE #{table}")
    end
  rescue ActiveRecord::StatementInvalid => e
    # A read-only replica or a restricted role cannot ANALYZE. The run is loaded
    # and correct either way; the next query is merely slower.
    Rails.logger.warn("ingest #{@run.id}: could not refresh planner statistics: #{e.message}")
  end

  # --- Value helpers -----------------------------------------------------------

  def at(row, index)
    return nil if index.nil?
    v = row[index]
    return nil if v.nil?
    v = v.strip
    NULLISH.include?(v) ? nil : v
  end

  def cast(value, type)
    return nil if value.nil?
    case type
    when "integer" then Integer(value, exception: false)
    when "float"   then Float(value, exception: false)
    when "boolean" then %w[1 true t yes y].include?(value.to_s.downcase)
    else value
    end
  end

  # SVTYPE values, for a symbolic ALT that does not say what it is itself.
  SVTYPE_CLASSES = {
    "DEL" => Allele::DEL, "DUP" => Allele::DUP, "INV" => Allele::INV, "INS" => Allele::INS,
    "CNV" => Allele::CNV, "BND" => Allele::BND
  }.freeze

  def classify_variant(ref, alt, hint = nil)
    # Before the length rules, which would read `*` as a one-base substitution
    # when REF is one base and as a deletion when it is longer.
    return Allele::SPANNING if alt == Allele::SPANNING_ALT

    if alt.start_with?("<")
      return symbolic_class(alt) || SVTYPE_CLASSES[hint.to_s.upcase] || Allele::CNV
    end
    return Allele::BND if alt.include?("[") || alt.include?("]")  # breakend
    rl = ref.length
    al = alt.length
    return Allele::SNV if rl == 1 && al == 1
    return Allele::INS if al > rl
    return Allele::DEL if rl > al
    return Allele::MNV if rl == al
    Allele::INDEL
  end

  # What a symbolic ALT says it is, read before SVTYPE because SVTYPE often says
  # less: DRAGEN's copy-number caller writes `<DEL>` and `<DUP>` with SVTYPE=CNV,
  # and GATK gCNV writes them with no SVTYPE, so reading SVTYPE first made every
  # one a direction-less CNV, which ClinGen dosage scoring cannot use. Read the
  # other way round, Manta's `<INS>` (SVTYPE=INS) and ExpansionHunter's `<STR12>`
  # had become copy-number calls too. Sub-types (`<DUP:TANDEM>`, `<DEL:ME:ALU>`)
  # take their first part; `<CN0>`/`<CN1>` are losses, `<CN3>` and up gains.
  # nil for anything else, which falls back to SVTYPE.
  def symbolic_class(alt)
    id = alt.delete_prefix("<").delete_suffix(">").upcase
    kind = id.split(":").first
    case kind
    when "DEL" then Allele::DEL
    when "DUP" then Allele::DUP
    when "INS" then Allele::INS
    when "INV" then Allele::INV
    when "CNV" then Allele::CNV
    else
      if kind.match?(/\ASTR\d*\z/)
        Allele::STR
      elsif (copies = kind[/\ACN(\d+)\z/, 1])
        copies.to_i < 2 ? Allele::DEL : (copies.to_i > 2 ? Allele::DUP : Allele::CNV)
      end
    end
  end

  # Pedigree role for a sample. Precedence: an explicit declaration (submitter
  # form, or the trio-merge caller) wins; then the single-sample default; then the
  # id-hint suggestion. Never inferred beyond that.
  #
  # The single-sample default is not a guess about relatedness — with one sample
  # there is no relationship to get wrong, and Sample's own contract says "a
  # singleton has one sample with role proband". Leaving it nil made every
  # `sample: "proband"` predicate in the cascade unresolvable for singleton
  # uploads, which is the most common real submission.
  # Explicit ROLES=, then a pedigree, then the filename heuristic. In that order
  # because each is a weaker statement than the one before: an argument someone
  # typed for this run, a file describing the family, and a guess from a sample
  # name.
  def effective_role(name, sample_count: nil)
    explicit = @sample_roles[name.to_s]
    return explicit if explicit.present?

    declared = @pedigree.dig(name.to_s, :pedigree_role)
    return declared if declared.present?

    return Sample::PROBAND if sample_count == 1
    StudyDesignResolver.suggest_role(name)
  end

  # The proband's HPO terms as submitted. Empty for every path that does not
  # collect them — the rake tasks, the JSON API without the field — which the
  # phenotype stage reports as a skip rather than as a phenotype that matched
  # nothing.
  def submitted_phenotype_terms
    return [] unless @job.respond_to?(:phenotype_terms)

    Array(@job.phenotype_terms)
  end

  # Whether this sample is affected, for the one case the file can actually settle.
  #
  # A submitter who typed the proband's phenotype has said the proband is
  # affected — that is what submitting a phenotype means. Everyone else stays nil,
  # which is "unknown", not "unaffected": an untested parent of an affected child
  # is exactly the person whose status must not be assumed, and writing false here
  # would let a de novo call rest on a fact nobody established. The rest of the
  # pedigree is F12's to collect.
  def affected_for(role)
    return nil unless role == Sample::PROBAND
    return nil if submitted_phenotype_terms.empty?

    true
  end

  # Everything the run knows about one person: what the pedigree said, with the
  # inferred role and phenotype-implied `affected` filling only what it did not.
  #
  # The pedigree wins on `affected` where it speaks, because it is a statement
  # about that individual; `affected_for` is an inference from the submitter having
  # typed a phenotype at all, and an inference should not overwrite a declaration.
  def sample_attributes(name, role)
    declared = @pedigree[name.to_s] || {}
    {
      pedigree_role: role,
      family_id: declared[:family_id],
      sex: declared[:sex],
      affected: declared.key?(:affected) ? declared[:affected] : affected_for(role)
    }
  end


  # joint_called for the run: forced when the caller knows (e.g. false for a merge of
  # separately-called per-sample files), else inferred from sample count.
  def resolved_joint_called(sample_count)
    return @joint_called_opt unless @joint_called_opt == :unset
    sample_count > 1 ? true : nil
  end

  def now
    @now ||= Time.current
  end

  def pipeline_version
    @pipeline_version ||= (ENV["GIT_SHA"].presence || "variant_ingest_v1")
  end

  # Reject a row: log the reason and return the empty record list.
  def reject(reason)
    Rails.logger.debug("[#{self.class.name}] rejected row: #{reason}") if defined?(Rails)
    []
  end
end
