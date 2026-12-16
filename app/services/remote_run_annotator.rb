# Annotates a run's alleles by calling the Python annotation service.
#
# Rails owns the relational model; Python owns the reference FASTA, ANNOVAR and
# every on-disk catalog. This class is the seam: it walks the run's alleles, posts
# batches of loci, and writes what comes back. It knows nothing about tabix or
# gnomAD field names, and the service knows nothing about Postgres.
# See docs/VARIANT_ANNOTATION_SEAM.md.
class RemoteRunAnnotator
  class Error < StandardError; end
  # Raised before a batch is asked when the caller's `stop:` says so: a cancel from
  # the status page, which a whole genome's annotation used to run on through.
  class Stopped < StandardError; end

  # Chosen from measurement, not intuition. Both sources have a large fixed cost per
  # call and almost none per locus, so small batches pay it over and over:
  #
  #     batch     ANNOVAR         gnomAD genomes
  #      1,000    265 loci/s        —
  #      5,000  1,203 loci/s    1,219 loci/s
  #     25,000  4,826 loci/s    2,702 loci/s
  #    100,000  9,650 loci/s    2,831 loci/s
  #
  # At 5,000 a whole-genome trio took eight hours, almost all of it ANNOVAR
  # reloading its 330 MB refGene database once per batch. 25,000 captures nearly all
  # of gnomAD's gain and most of ANNOVAR's while keeping a request near 2 MB up and
  # 5 MB down; 100,000 would save another nine minutes for a 20 MB response and a
  # much more expensive retry when one fails.
  BATCH_SIZE = Integer(ENV.fetch("VARIANT_ANNOTATE_BATCH", 25_000))

  # Requests outstanding at once, from the second batch on. A batch is about 35 s
  # of work on the pipeline host and 20 s of writing here, and asked one at a time
  # each side sat idle while the other worked: GIAB's whole-genome RTG trio
  # (7.3 million alleles) annotated at 470 loci/s with the host at load 18 of 48
  # cores. Capped at 4 because every batch already fans out to VEP_FORK and
  # VARIANT_QUERY_WORKERS processes of its own.
  IN_FLIGHT = Integer(ENV.fetch("VARIANT_ANNOTATE_IN_FLIGHT", 2))

  # Which loci the predictors (SpliceAI, VEP, dbNSFP and the rest) are asked about
  # for a submission. "rare": only those below 1% in gnomAD or absent from it,
  # because every filter pass requires that and the evidence stages read the
  # predictors only for candidates. On GIAB's RTG trio 86% of alleles were at 1%
  # or more, and the predictors' fields were 58% of each one's stored
  # annotation. Frequency and consequence still reach every allele. Callers that
  # want every allele scored, such as the benchmark, leave `predictors:` unset.
  SUBMISSION_PREDICTORS = ENV.fetch("VARIANT_PREDICTORS", "rare")

  # The first batch's answer, given before any thread is started: it is asked on
  # the job's own thread, so the client is loaded there and not inside a request.
  Answered = Struct.new(:value)

  # Not a key of this class's choosing. FilterSetEvaluator joins allele_annotations
  # on `source_key = AlleleAnnotation::NATIVE_SOURCE` whenever the run's provider is
  # euglid_native, which is what VcfTableIngester sets. Writing under any other key
  # would annotate every allele successfully and leave the cascade reading nothing —
  # a silent dead end, not an error.
  def initialize(run, sources: nil, batch_size: BATCH_SIZE, client: PythonAnnotationClient,
                 in_flight: IN_FLIGHT, predictors: nil, stop: nil)
    @run = run
    @stop = stop
    @sources = sources
    @batch_size = batch_size
    @client = client
    @in_flight = Integer(in_flight).clamp(1, 4)
    @predictors = predictors.presence
  end

  # Returns a receipt hash suitable for analysis_runs.tool_versions.
  #
  # Requests run in threads; everything that touches the database stays on this
  # one. Answers are written in the order the batches were asked, so a run
  # annotated with requests overlapping ends up exactly as one annotated a batch at
  # a time, and a batch that fails fails the run as it always did.
  def annotate!
    @processed = 0
    @matched = 0
    @outcomes = {}
    # F14. Filled from the first batch's response and used from the second on: the
    # fingerprint has to come from what the service actually reported, and the
    # only way to learn that is to ask it once. One batch of 25,000 out of a
    # trio's two hundred is a cheap price for not assuming the catalogs are what
    # they were last time. That is also why the first batch is answered before the
    # second is asked: until then nothing can be served from or stored in the cache.
    @cache = AnnotationCache.new(nil)
    @reference = reference_mode?
    @from_cache = 0
    @waiting = 0.0
    @writing = 0.0
    started = monotonic
    pending = []

    begin
      each_ordered_batch do |alleles|
        raise Stopped, "stopped before batch at #{alleles.first.chrom_label}:#{alleles.first.pos}" if @stop&.call
        alleles = serve_from_cache(alleles)
        next if alleles.empty?

        pending << [ alleles.map(&:id), ask(loci_for(alleles), async: @cache.usable?) ]
        absorb!(pending.shift) while pending.size > (@cache.usable? ? @in_flight - 1 : 0)
      end
      absorb!(pending.shift) until pending.empty?
    ensure
      # Only on the way out of a failure: an answer nobody will write is not worth
      # waiting the length of the request timeout for.
      pending.each { |_, request| request.kill if request.is_a?(Thread) }
    end

    publish_available_fields!(@outcomes)
    receipt(@processed, @matched, @outcomes, @cache, @from_cache, monotonic - started)
  end

  private

  def serve_from_cache(alleles)
    return serve_by_reference(alleles) if @reference

    cached = @cache.fetch(alleles.map(&:id))
    return alleles if cached.empty?

    # Written through the same writer, with the same ownership rule, so a cached
    # allele and a freshly derived one end up indistinguishable on the run — which
    # is the point.
    AlleleAnnotationWriter
      .new(@run, source_key: AlleleAnnotation::NATIVE_SOURCE, owns: @cached_owns)
      .merge!(cached)
    @from_cache += cached.size
    @matched += cached.size
    @processed += cached.size
    alleles.reject { |a| cached.key?(a.id) }
  end

  # Reference mode: an allele the cache already holds at the run's base needs
  # nothing written at all. The run reads it from the cache (RunPayloads), so all
  # this has to learn is which alleles those are, without their payloads.
  def serve_by_reference(alleles)
    cached = @cache.cached_ids(alleles.map(&:id)).to_set
    return alleles if cached.empty?

    @from_cache += cached.size
    @matched += cached.size
    @processed += cached.size
    alleles.reject { |a| cached.include?(a.id) }
  end

  # Whether this run stores its catalog fields only in the shared cache.
  #
  # Only for a whole annotation (no SOURCES=): a partial one layers onto the run's
  # own rows, which win over the base. And only for a run with no rows of its own
  # yet, or one already in reference mode: an older run's rows hold full copies,
  # which would shadow any base, so it keeps annotating the old way.
  def reference_mode?
    return false if @sources.present?
    return true if RunPayloads.base_snapshot(@run)

    !AlleleAnnotation.where(analysis_run_id: @run.id, source_key: AlleleAnnotation::NATIVE_SOURCE).exists?
  end

  # The first answer names the snapshot. A run in reference mode records it as
  # its base at once, not at the end, so a retry after a failure resumes reading
  # the same layer; and drops from its own rows the fields the base now supplies,
  # so a field left on the run by an earlier base cannot shadow the new one. For
  # a new run there are no rows; for a re-annotated one, only its candidates'.
  def adopt_base!(snapshot, owned)
    retract = owned.map { |field| ActiveRecord::Base.connection.quote(field) }.join(", ")
    if retract.present?
      AlleleAnnotation.where(analysis_run_id: @run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
                      .where("jsonb_exists_any(payload, ARRAY[#{retract}])")
                      .update_all(Arel.sql("payload = payload - ARRAY[#{retract}]::text[], updated_at = now()"))
    end
    @run.reload
    versions = @run.tool_versions.to_h.deep_dup
    versions[RunPayloads::BASE_KEY] = { "snapshot" => snapshot, "recorded_at" => Time.current.utc.iso8601 }
    @run.update!(tool_versions: versions)
  end

  def loci_for(alleles)
    alleles.map do |allele|
      # end_pos and variant_class are for the copy-number source, which matches
      # a region rather than an allele. Every other source ignores them. They
      # are sent for every allele rather than only for SVs because deciding
      # what counts as one is the annotator's judgement, not the caller's: the
      # ingester classes both a 3 bp sequence deletion and a 2 Mb <DEL> as DEL,
      # and only the span separates them.
      { key: allele.id, chrom: allele.chrom_label, pos: allele.pos,
        ref: allele.ref, alt: allele.alt,
        end_pos: allele.end_pos, variant_class: allele.variant_class }
    end
  end

  # The thread does nothing but the HTTP call: no database connection, nothing
  # written. Its exception is raised again where its value is read.
  def ask(loci, async:)
    call = -> { @client.annotate(loci: loci, sources: @sources, run_id: @run.id, predictors: @predictors) }
    return Answered.new(call.call) unless async

    Thread.new do
      Thread.current.report_on_exception = false
      call.call
    end
  end

  def absorb!((ids, request))
    asked = monotonic
    response = request.value
    @waiting += monotonic - asked

    written = monotonic
    patches = build_patches(response)
    snapshot = AnnotationCache.fingerprint(response["sources"])

    # Learn the snapshot from the first answer, then start caching against it.
    unless @cache.usable?
      @cached_owns = AnnotationCache.owned_fields(response["sources"])
      @cache = AnnotationCache.new(snapshot) if snapshot
      adopt_base!(snapshot, @cached_owns) if @reference && snapshot
    end

    # A batch is cached only under the snapshot that produced it. One whose sources
    # answered differently (a source failed for it) is not what that snapshot
    # means, so it is written to the run's own rows and nowhere shared.
    matches_cache = snapshot.present? && snapshot == @cache.snapshot
    writer_for(response).merge!(patches) if patches.any? && !(@reference && matches_cache)
    retract_unmatched!(ids - patches.keys, owned_fields(response)) unless @reference
    @cache.store!(patches) if patches.any? && matches_cache
    @writing += monotonic - written

    @processed += ids.size
    @matched += patches.size
    merge_outcomes!(@outcomes, response["sources"])
  end

  def monotonic = Process.clock_gettime(Process::CLOCK_MONOTONIC)

  # Batches are grouped by chromosome and ordered by position. This is a
  # requirement of the seam, not an optimization: every catalog is position-sorted
  # BGZF read through tabix, so an ordered batch is one forward pass per contig
  # while a batch scattered in allele_id order is thousands of random seeks. The
  # service sorts defensively but cannot recover locality lost by splitting one
  # chromosome across several batches.
  # Grouped on (assembly_accession, chromosome_accession) rather than chrom_label
  # because alleles already carries a btree on exactly that prefix plus pos —
  # `idx_on_assembly_accession_chromosome_accession_pos`. Walking chrom_label
  # instead would need its own index or a sort of millions of rows per contig.
  # The service still receives chrom_label ("chr1"), which is the form gnomAD and
  # ANNOVAR expect.
  def each_ordered_batch
    contigs = alleles_scope.distinct
                           .order(:assembly_accession, :chromosome_accession)
                           .pluck(:assembly_accession, :chromosome_accession)
    contigs.each do |assembly, accession|
      each_keyset_page(assembly, accession) { |batch| yield batch }
    end
  end

  # Keyset pagination on (pos, id), NOT find_in_batches.
  #
  # find_in_batches silently discards any custom order and iterates by primary key
  # — it even says so ("Scoped order is ignored"). That turns an intended forward
  # walk along the chromosome into allele_id order, which is insertion order and
  # effectively random with respect to position. Every catalog is position-sorted
  # BGZF behind tabix, so the difference is one sequential pass versus thousands of
  # backward seeks per batch.
  #
  # `cursor:` would express this in Rails 8, but the scope joins run_variants and
  # `id` is ambiguous across the two tables. A row-value comparison is unambiguous,
  # uses the (chrom_label, pos) index directly, and does not re-scan skipped rows
  # the way OFFSET would.
  def each_keyset_page(assembly, accession)
    last_pos = nil
    last_id = nil
    base = alleles_scope.where(assembly_accession: assembly, chromosome_accession: accession)
    loop do
      scope = base.order(:pos, :id).limit(@batch_size)
      if last_pos
        scope = scope.where("(alleles.pos, alleles.id) > (?, ?)", last_pos, last_id)
      end
      batch = scope.to_a
      break if batch.empty?

      yield batch
      last_pos = batch.last.pos
      last_id  = batch.last.id
      break if batch.size < @batch_size
    end
  end

  def alleles_scope
    Allele.joins(:run_variants).where(run_variants: { analysis_run_id: @run.id })
  end

  # The fields of every source that actually ran, which are the ones this batch is
  # entitled to overwrite *and* to remove.
  #
  # Only "ok" sources. A source that could not run did not look, so it has no
  # standing to retract what a previous run found — and retracting on failure
  # would turn a missing catalog into silent data loss.
  #
  # This is what stops a rule change leaving a stale value behind: when the
  # structural source tightened its frequency rule and stopped emitting
  # cnv_population_frequency for two calls, jsonb `||` left the old 1.0 standing,
  # and that field is what the rarity filter reads.
  def writer_for(response)
    AlleleAnnotationWriter.new(@run, source_key: AlleleAnnotation::NATIVE_SOURCE, owns: owned_fields(response))
  end

  def owned_fields(response)
    Hash(response["sources"]).values
                             .select { |status| status["status"] == "ok" }
                             .flat_map { |status| Array(status["fields"]) }.uniq
  end

  # The service answers only for alleles it found something for, so an allele
  # that a source stopped matching gets no patch, and the writer never reaches
  # its row: the source's old fields would stand. That is how a rebuilt,
  # smaller GIAB track left `in_giab_difficult` on every allele it no longer
  # covered, on runs re-annotated with SOURCES=genomic_context (2026-12-08),
  # and the verdict went on reading it. So the same fields
  # the writer is entitled to remove, those of the sources that ran, are removed
  # from the rows of the alleles asked about and not answered. Not in reference
  # mode, where adopt_base! has already taken them off the run's rows.
  def retract_unmatched!(ids, owned)
    return if ids.empty? || owned.empty?

    connection = AlleleAnnotation.connection
    fields = owned.map { |field| connection.quote(field) }.join(", ")
    ids.each_slice(10_000) do |slice|
      AlleleAnnotation.where(analysis_run_id: @run.id, source_key: AlleleAnnotation::NATIVE_SOURCE, allele_id: slice)
                      .where("jsonb_exists_any(payload, ARRAY[#{fields}])")
                      .update_all(Arel.sql("payload = payload - ARRAY[#{fields}]::text[], updated_at = now()"))
    end
  end

  def build_patches(response)
    Array(response["results"]).each_with_object({}) do |result, patches|
      payload = result["annotations"]
      next if payload.blank?
      # The service echoes the key it was given; ours is always an allele id.
      patches[Integer(result["key"])] = payload
    end
  end

  # Accumulate per-source status across batches. Counts add up; a source that fails
  # in ANY batch is reported as failed for the run rather than being averaged away —
  # a partially annotated field is not one the cascade can trust.
  def merge_outcomes!(outcomes, sources)
    Hash(sources).each do |name, status|
      entry = outcomes[name] ||= {
        "status" => status["status"], "fields" => status["fields"] || [],
        "processed" => 0, "matched" => 0, "batches" => 0
      }
      entry["batches"] += 1
      entry["processed"] += status["processed"].to_i
      entry["matched"] += status["matched"].to_i
      # Summed across batches, not averaged: the useful question is where a
      # 78-minute run actually went, and without this the receipt cannot answer it.
      entry["seconds"] = (entry["seconds"].to_f + status["seconds"].to_f).round(1)
      entry["catalog"] ||= status["catalog"]
      # How the source decided a match. Not uniform across sources any more: the
      # copy-number catalogs match a region by reciprocal overlap, and a receipt
      # that recorded that as an exact allele match would misstate the provenance
      # of every CNV annotation on the run.
      entry["match_method"] ||= status["match_method"]
      # Anything else the source declared about how it was configured — ANNOVAR's
      # splicing window being the one that changes what its answers mean. Copied
      # through rather than enumerated: this method knowing the name of every
      # setting is what made the last one impossible to record, and a receipt that
      # drops it leaves the run unable to say which window it was annotated at.
      # First batch wins, as with catalog and match_method above.
      status.each { |key, value| entry[key] = value unless entry.key?(key) }
      if status["status"] != "ok"
        entry["status"] = status["status"]
        entry["reason"] = status["reason"]
      end
    end
  end

  # Declare the annotated fields on the run itself.
  #
  # FilterSetEvaluator decides what it can evaluate from analysis_runs.available_fields,
  # a column the ingester writes once and nothing has updated since. Writing 333,740
  # correct annotation rows therefore changed nothing: the cascade still reported
  # gnomad_exome_all as a field the run does not carry, because as far as the run was
  # concerned it did not.
  #
  # A source that ran and matched nothing still counts as available. That is the
  # difference the whole design turns on — "looked up, absent from gnomAD" is a null
  # the `lt_or_null` operator treats as rare, whereas "never looked" must stay
  # unavailable so the pass reports NOT EVALUATED instead of passing everything.
  def publish_available_fields!(outcomes)
    annotated = outcomes.values.select { |o| o["status"] == "ok" }.flat_map { |o| o["fields"] }
    return if annotated.empty?

    # Re-read rather than reusing @run: the ingest wrote available_fields and this
    # runs long enough afterwards that the in-memory copy may be stale.
    run = AnalysisRun.find(@run.id)
    merged = (run.available_fields.to_a + annotated).uniq.sort
    run.update!(available_fields: merged)
    @run.reload
  end

  def receipt(processed, matched, outcomes, cache = nil, from_cache = 0, seconds = nil)
    merged = merged_sources(outcomes)
    {
      "status" => merged.values.any? { |o| o["status"] != "ok" } ? "partial" : "complete",
      "completed_at" => Time.current.utc.iso8601,
      "alleles_processed" => processed,
      "alleles_matched" => matched,
      "batch_size" => @batch_size,
      "in_flight" => @in_flight,
      # Which loci the predictors were asked about; each source asked only about
      # rare ones also records the rule as its `applied_to`.
      "predictors" => @predictors || "all",
      # Where the wall time went: waiting for answers, or writing them. The rest is
      # reading pages and the cache. What to make faster next is whichever of the
      # first two is larger.
      "seconds" => {
        "total" => seconds&.round(1), "waiting_on_service" => @waiting&.round(1),
        "writing" => @writing&.round(1)
      }.compact,
      # F14. Reported separately and never folded into the per-source counts: a
      # source's `processed` has to keep meaning "loci this source actually
      # looked at". An allele served from cache was answered by a previous run's
      # invocation of that source, at the snapshot named here, and a receipt that
      # counted it as work done this time would misstate the provenance.
      "cache" => {
        "snapshot" => cache&.snapshot,
        # True when the run's catalog fields are read from this snapshot rather
        # than copied onto the run (RunPayloads).
        "referenced" => @reference,
        "alleles_served" => from_cache,
        "alleles_derived" => processed - from_cache
      },
      # What this invocation touched, as distinct from what the run now carries.
      "sources_last_run" => outcomes.keys.sort,
      "sources" => merged,
      # Fields the run genuinely cannot answer for. Recorded explicitly so the
      # cascade reports NOT EVALUATED for them instead of treating a missing
      # annotation as "no evidence" and passing every variant in the genome.
      #
      # Derived from the merged set, not this invocation's: a SOURCES=dbnsfp run
      # has nothing to say about gnomAD's fields, and reporting them unavailable
      # because it did not run would revoke annotations already on the run.
      "unavailable_fields" => merged.values.reject { |o| o["status"] == "ok" }
                                    .flat_map { |o| o["fields"] }.uniq
    }
  end

  # SOURCES= annotates a subset, and the receipt is the run's provenance record,
  # not this invocation's log. Assigning it wholesale erased what came before: a
  # SOURCES=dbnsfp run left tool_versions claiming dbNSFP was the only source ever
  # applied, while 5.2M gnomAD and ANNOVAR annotations sat in allele_annotations
  # unaccounted for. Each entry carries its own completed_at so a merged receipt
  # still says how old every source's data is.
  def merged_sources(outcomes)
    stamped = outcomes.transform_values do |o|
      o.merge("completed_at" => Time.current.utc.iso8601)
    end
    # Re-read rather than trusting @run: this runs at the end of a job long
    # enough that the in-memory copy predates anything else that touched the run.
    prior = AnalysisRun.find(@run.id).tool_versions.to_h.dig("_annotate", "sources").to_h
    prior.merge(stamped)
  end
end
