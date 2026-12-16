# Annotations an allele already has, from the same catalogs (F14).
#
# `alleles` is global and deduplicated; `allele_annotations` was written per run.
# Since roughly 93% of a trio's alleles are common variants, the next trio
# re-derives what the pipeline already holds — and re-deriving is not cheap. It is
# an ANNOVAR invocation and a tabix seek into multi-GB BGZF per source. The
# remediation document calls this the largest available speedup and it is.
#
# **What is cached, and what is not.** A native payload is a pure function of the
# allele and the catalogs read. It contains nothing about the run: no genotype, no
# depth, no inheritance — those live on `run_variants` and `variant_calls` and are
# never touched here. So a cache row is keyed on `(allele_id, source_key,
# catalog_snapshot)` with `analysis_run_id NULL`, and the per-run row is still
# written exactly as before.
#
# **Why the per-run row survives.** The obvious design is to join the shared layer
# at query time and drop the duplicate. `FilterSetEvaluator` joins
# `aa.analysis_run_id = run_variants.analysis_run_id`, and its contract is that an
# AND across gnomAD and consequence fields observes both on *one* joined row.
# Merging a run row and a cache row into one at query time means a lateral merge in
# the hot path of every filter pass, for a saving in storage rather than in time.
# The expense this fix targets is derivation, not rows: skipping the service call
# is the whole win, and it is available without touching the filter SQL at all.
# That equality also means a cache row can never be picked up by a filter — NULL
# is not equal to a run id — so the cache cannot change what any pass matches.
#
# **The snapshot is the honest part.** A cached payload outlives the catalogs that
# produced it unless something says which those were. Rebuild gnomAD and, without
# a snapshot, the next run is served frequencies from the previous release with
# nothing to indicate it — the exact class of silent staleness this pipeline is
# being remediated for. The fingerprint is taken from what the service reports
# about itself for the sources that actually answered, so a changed catalog, a
# changed setting, or a source dropping out all miss the cache instead.
class AnnotationCache
  SOURCE_KEY = AlleleAnnotation::NATIVE_SOURCE

  # Bumped when the fingerprint's *inputs* change, so old rows miss rather than
  # being compared against a differently-computed key.
  SCHEME = "v1".freeze

  LOOKUP_BATCH = 5_000

  # idx_allele_annotations_cache, a partial unique index: the predicate is part
  # of the conflict target or Postgres will not infer it.
  CONFLICT = "(allele_id, source_key, catalog_snapshot) WHERE analysis_run_id IS NULL".freeze
  REPLACE = "payload = excluded.payload, updated_at = excluded.updated_at".freeze

  attr_reader :snapshot, :source_key

  # A fingerprint of the source configuration that produced a batch of answers.
  #
  # Taken from an annotate response rather than from `/variants/health`, because
  # health reports availability and detail while the response also carries what
  # each source was *configured with* — ANNOVAR's splicing window being the one
  # that changes what its answers mean. Only sources that answered are included:
  # a run where a catalog was missing must not be able to serve a run where it
  # was present.
  def self.fingerprint(sources)
    ok = Hash(sources).select { |_name, status| status["status"] == "ok" }
    return nil if ok.empty?

    material = ok.keys.sort.map do |name|
      status = ok[name]
      # Everything the source declared about itself, minus what varies per batch.
      config = status.except("processed", "matched", "seconds", "batches", "status")
      "#{name}=#{config.sort.to_h.to_json}"
    end
    "#{SCHEME}:#{Digest::SHA256.hexdigest(material.join("\n"))[0, 32]}"
  end

  # The fields the cached payloads are entitled to assert — and therefore to
  # retract. Same rule as RemoteRunAnnotator#writer_for: only sources that ran.
  def self.owned_fields(sources)
    Hash(sources).values
                 .select { |status| status["status"] == "ok" }
                 .flat_map { |status| Array(status["fields"]) }.uniq
  end

  # Cache rows nothing can use any more.
  #
  # A catalog rebuild changes the fingerprint, and every row at the old one is
  # dead the moment no run references it — but they do not go anywhere. Across a
  # year of gnomAD, dbNSFP and VEP releases that is one full copy of the
  # annotation set per rebuild, retained forever, and nothing was ever going to
  # read them again.
  #
  # Two conditions, both required. A snapshot no run's receipt names, *and* a row
  # untouched for `grace`. The second is what makes this safe to run while an
  # annotation is in flight: a run learns its snapshot from the first batch's
  # response and does not record it on the run until the receipt is written, so
  # for the length of a run there are live cache rows no run yet points at.
  #
  # Returns what it would delete when `dry_run`, which is the default: this
  # removes derived data, and the count is worth reading before the deletion.
  def self.prune!(grace: 2.days, dry_run: true, source_key: SOURCE_KEY)
    live = referenced_snapshots
    dead = AlleleAnnotation.where(analysis_run_id: nil, source_key: source_key)
                           .where("updated_at < ?", grace.ago)
    dead = dead.where.not(catalog_snapshot: live) if live.any?

    by_snapshot = dead.group(:catalog_snapshot).count
    deleted = dry_run ? 0 : dead.delete_all
    { "live_snapshots" => live.sort, "prunable" => by_snapshot,
      "rows" => by_snapshot.values.sum, "deleted" => deleted, "dry_run" => dry_run }
  end

  # Every snapshot some run's receipt names.
  #
  # Read in SQL rather than by loading each run's tool_versions: the path is a
  # jsonb extraction and a hash key lookup in Ruby would mean pulling every
  # receipt on the instance back to answer a question about one string.
  SNAPSHOT_PATH = "analysis_runs.tool_versions #>> '{_annotate,cache,snapshot}'".freeze
  # A run annotated in reference mode stores its catalog fields only here, under
  # this snapshot (RunPayloads). Pruning it would empty the run, so it is live for
  # as long as the run exists, whatever its last receipt names.
  BASE_PATH = "analysis_runs.tool_versions #>> '{_annotation_base,snapshot}'".freeze

  def self.referenced_snapshots
    [ SNAPSHOT_PATH, BASE_PATH ].flat_map do |path|
      AnalysisRun.where("#{path} IS NOT NULL").distinct.pluck(Arel.sql(path))
    end.compact.uniq
  end

  # What the cache currently holds, per snapshot, and which of those any run still
  # points at. The question this answers is "is the cache paying for itself" and
  # the honest answer needs both numbers.
  def self.inventory(source_key: SOURCE_KEY)
    live = referenced_snapshots.to_set
    AlleleAnnotation.where(analysis_run_id: nil, source_key: source_key)
                    .group(:catalog_snapshot)
                    .pluck(Arel.sql("catalog_snapshot, COUNT(*), MAX(updated_at)"))
                    .map { |snapshot, rows, at|
                      { "snapshot" => snapshot, "rows" => rows,
                        "referenced" => live.include?(snapshot),
                        "last_written" => at&.utc&.iso8601 }
                    }.sort_by { |e| -e["rows"] }
  end

  def initialize(snapshot, source_key: SOURCE_KEY)
    @snapshot = snapshot
    @source_key = source_key
  end

  def usable? = @snapshot.present?

  # Which of `allele_ids` are already annotated at this snapshot. All a run in
  # reference mode needs to know: it reads the payloads from here later and never
  # copies them.
  def cached_ids(allele_ids)
    return [] unless usable?

    Array(allele_ids).each_slice(LOOKUP_BATCH).flat_map do |slice|
      AlleleAnnotation.where(analysis_run_id: nil, source_key: @source_key,
                             catalog_snapshot: @snapshot, allele_id: slice).pluck(:allele_id)
    end
  end

  # { allele_id => payload } for those of `allele_ids` already annotated at this
  # snapshot. Absent ids are simply absent — a miss is not an empty payload, and
  # a source that legitimately found nothing still wrote `{}` on a hit.
  def fetch(allele_ids)
    return {} unless usable?

    Array(allele_ids).each_slice(LOOKUP_BATCH).each_with_object({}) do |slice, out|
      rows = AlleleAnnotation
        .where(analysis_run_id: nil, source_key: @source_key,
               catalog_snapshot: @snapshot, allele_id: slice)
        .pluck(:allele_id, :payload)
      rows.each { |allele_id, payload| out[allele_id] = payload }
    end
  end

  # Record what the service just derived, so the next run does not derive it again.
  #
  # `payload` replaces rather than merges: unlike a run row, which several stages
  # patch in turn, a cache row belongs to one snapshot of one source set and the
  # patch it was built from *is* the whole answer. Merging here would let a payload
  # from a partial run accumulate fields no single catalog state ever produced.
  #
  # Through AlleleAnnotationWriter.bulk_upsert!, which says why it is not upsert_all.
  def store!(patches)
    return 0 unless usable?
    return 0 if patches.blank?

    AlleleAnnotationWriter.bulk_upsert!(
      patches, run_id: nil, source_key: @source_key, catalog_snapshot: @snapshot,
               conflict: CONFLICT, on_duplicate: REPLACE
    )
  end
end
