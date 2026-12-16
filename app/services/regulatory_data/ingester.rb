module RegulatoryData
  # Resolves organism-matched evidence to unambiguous assembled gene loci.
  # Stage/merge all source records before publishing in one transaction.
  class Ingester
    BATCH_SIZE = 5_000

    Stats = Struct.new(
      :inserted,
      :updated,
      :unresolved_source,
      :unresolved_target,
      :self_loops,
      :low_confidence,
      :per_source,
      :organism_matched,
      :source_keys,
      :backup_path,
      keyword_init: true
    )

    def initialize(genome:, adapters: nil, job_id: nil, include_low_confidence: false, sources_dir: nil, replace: false)
      @replace = replace
      raise ArgumentError, "Replacement requires organism-selected source files" if replace && adapters
      @genome      = genome
      @job_id      = job_id
      @include_low_confidence = include_low_confidence
      @sources_dir = sources_dir || Rails.root.join("tmp/regulatory")

      if adapters
        # Caller supplied adapters explicitly (tests / custom pipelines); skip
        # organism gating — they own the selection.
        @adapters         = adapters
        @organism_matched = nil
        @source_keys      = nil
      else
        @adapters         = default_adapters
        @organism_matched = @adapters.any?
      end
    end

    # Inferred links come from one computed source and never merge with curated
    # evidence (the edge key includes source_db); they rank below every tier.
    CONFIDENCE_RANK = { "inferred" => -1, "low" => 0, "medium" => 1, "high" => 2 }.freeze

    def run!
      stats = Stats.new(
        inserted: 0, updated: 0,
        unresolved_source: 0, unresolved_target: 0,
        self_loops: 0, low_confidence: 0,
        per_source: Hash.new(0),
        organism_matched: @organism_matched,
        source_keys: @source_keys
      )

      if @adapters.empty?
        raise "No organism-matched sources available for replacement" if @replace
        report_progress(
          "No regulatory source matches organism taxid=#{@genome.organism_id.inspect}; skipping"
        )
        return stats
      end

      build_lookup!

      now = Time.current

      # Buffer keyed by (source_gene_id, target_gene_id, source_db) — the
      # canonical edge identity. TFLink (and other aggregators) emit multiple
      # rows per edge with different detection methods / PMID subsets, and
      # Postgres ON CONFLICT can't handle multiple rows with the same conflict
      # key in a single INSERT, so we merge in-memory before flushing.
      buffer = {}

      @adapters.each do |adapter|
        report_progress("Ingesting #{adapter.source_db}")

        keep_low = @include_low_confidence || adapter.keeps_low_confidence?
        adapter.each_record do |record|
          if !keep_low && record.confidence == "low"
            stats.low_confidence += 1
            next
          end

          source_id = resolve_gene(record.source_ncbi_id, record.source_symbol, record.source_locus, record.source_uniprot)
          unless source_id
            stats.unresolved_source += 1
            next
          end

          target_id = resolve_gene(record.target_ncbi_id, record.target_symbol, record.target_locus, record.target_uniprot)
          unless target_id
            stats.unresolved_target += 1
            next
          end

          if source_id == target_id
            stats.self_loops += 1
            next
          end

          merge_into_buffer!(buffer, source_id, target_id, record, now)
          stats.per_source[record.source_db] += 1
        end
      end

      @genome.with_lock do
        if @replace
          existing = GeneInteraction.where(genome_id: @genome.id)
          staged_sources = buffer.values.map { |row| row[:source_db] }.uniq
          required_sources = (@adapters.map(&:source_db) + existing.distinct.pluck(:source_db)).uniq
          raise "Replacement has empty or missing sources" unless (required_sources - staged_sources).empty?

          directory = Rails.root.join("tmp/regulatory/backups")
          FileUtils.mkdir_p(directory)
          path = directory.join("#{@genome.accession_number}-#{SecureRandom.hex(8)}.jsonl")
          File.open(path, File::WRONLY | File::CREAT | File::EXCL, 0o600) do |file|
            existing.find_each { |row| file.puts(row.attributes.to_json) }
          end
          stats.backup_path = path.to_s
          existing.delete_all
        end
        buffer.values.each_slice(BATCH_SIZE) do |rows|
          GeneInteraction.upsert_all(rows, unique_by: %i[source_gene_id target_gene_id source_db])
          stats.inserted += rows.size
        end
        @genome.touch
      end
      report_progress("Regulatory enrichment complete (#{stats.inserted} edges)")
      stats
    end

    private

    # Merge a record into the buffer keyed by edge tuple. Multiple TFLink
    # rows for the same TF→target pair collapse to one row whose PMIDs and
    # evidence strings are unioned, with the highest confidence retained.
    def merge_into_buffer!(buffer, source_id, target_id, record, now)
      key = [ source_id, target_id, record.source_db ]
      existing = buffer[key]

      if existing.nil?
        buffer[key] = {
          source_gene_id:   source_id,
          target_gene_id:   target_id,
          genome_id:        @genome.id,
          interaction_type: record.interaction_type,
          confidence:       record.confidence,
          source_db:        record.source_db,
          source_record_id: record.source_record_id,
          evidence:         record.evidence.to_s,
          pubmed_ids:       Array(record.pubmed_ids).dup,
          created_at:       now,
          updated_at:       now
        }
        return
      end

      # A source reporting opposite/unknown effects must not become whichever
      # sign happened to be encountered first. Retain all evidence text.
      if existing[:interaction_type] != record.interaction_type
        existing[:interaction_type] = "binds"
      end
      existing[:pubmed_ids] = (existing[:pubmed_ids] + Array(record.pubmed_ids)).uniq
      merged_evidence = (existing[:evidence].to_s.split(" / ") + record.evidence.to_s.split(" / "))
                          .map(&:strip).reject(&:empty?).uniq
      existing[:evidence] = merged_evidence.join(" / ")

      if CONFIDENCE_RANK[record.confidence].to_i > CONFIDENCE_RANK[existing[:confidence]].to_i
        existing[:confidence] = record.confidence
      end
    end

    def build_lookup!
      scope = @genome.genes.where("start > 0 AND stop >= start")
      contigs = @genome.chromosomes.where(role: [ nil, "assembled-molecule" ])
      scope = scope.where(chromosome_accession: contigs.select(:chr_accession)) if @genome.chromosomes.exists?
      rows = scope.order(:id).pluck(:id, :gene_id, :symbol, :locus_tag, :chromosome_accession, :start, :stop, :uniprot_accession)
      @by_ncbi = unique_lookup(rows, 1)
      @by_symbol = unique_lookup(rows, 2)
      @by_locus = unique_lookup(rows, 3)
      @by_uniprot = unique_lookup(rows, 7)
    end

    # Identical duplicate rows resolve to the oldest row. Distinct loci sharing
    # an identifier stay unresolved rather than being assigned arbitrarily.
    def unique_lookup(rows, column)
      rows.group_by { |row| row[column].is_a?(String) ? row[column].downcase : row[column] }
          .each_with_object({}) do |(key, matches), index|
        next if key.blank?
        index[key] = matches.first[0] if matches.map { |row| row[4, 3] }.uniq.one?
      end
    end

    def resolve_gene(ncbi_id, symbol, locus, uniprot = nil)
      return @by_ncbi[ncbi_id] if ncbi_id
      return @by_uniprot[uniprot.downcase] if uniprot.present? && @by_uniprot[uniprot.downcase]

      if symbol.present?
        s = symbol.downcase
        return @by_symbol[s] if @by_symbol[s]
        return @by_locus[s]  if @by_locus[s]
      end

      if locus.present?
        l = locus.downcase
        return @by_locus[l] if @by_locus[l]
      end

      nil
    end

    # Build adapters from the on-disk source files, but only include files that
    # belong to this genome's organism (matched by NCBI taxid via
    # SourceCatalog). A yeast genome therefore never ingests the human/mouse
    # TFLink + TRRUST files, which would otherwise produce false-positive edges
    # wherever gene symbols happen to collide across species.
    def default_adapters
      taxid = @genome.organism_id

      tflink    = matching_files("tflink", taxid)
      tflink_ls = matching_files("tflink_ls", taxid)
      trrust    = matching_files("trrust", taxid)
      yeastract = matching_files("yeastract", taxid)
      pea_atlas = matching_files("pea_atlas", taxid)
      collectri = matching_files("collectri", taxid)
      go        = matching_files("go", taxid)

      @source_keys = SourceCatalog.keys_for_taxid(taxid)

      adapters = []
      adapters << TflinkAdapter.new(tsv_paths: tflink)       if tflink.any?
      adapters << TflinkLargeScaleAdapter.new(tsv_paths: tflink_ls) if tflink_ls.any?
      adapters << TrrustAdapter.new(tsv_paths: trrust)       if trrust.any?
      adapters << YeastractAdapter.new(tsv_paths: yeastract) if yeastract.any?
      adapters << PeaAtlasAdapter.new(tsv_paths: pea_atlas)  if pea_atlas.any?
      adapters << CollectriAdapter.new(tsv_paths: collectri) if collectri.any?
      adapters << GoAdapter.new(tsv_paths: go)               if go.any?
      # GTRD keeps one file per factor in a directory per species.
      @source_keys.each do |key|
        files = Dir.glob(@sources_dir.join("gtrd", key, "*.txt").to_s).sort
        next if files.empty?

        adapters << GtrdAdapter.new(tsv_paths: files, idmapping_path: @sources_dir.join("gtrd", "#{key}.idmapping.tab.gz").to_s,
                                    locus_prefix: SourceCatalog.locus_prefix_for(key))
      end
      adapters
    end

    def matching_files(db, taxid)
      Dir.glob(@sources_dir.join(db, "*.{tsv,tsv.gz,gaf.gz}").to_s).select do |path|
        key = SourceCatalog.organism_key_for(db, File.basename(path).delete_suffix(".gz").delete_suffix(".tsv").delete_suffix(".gaf"))
        SourceCatalog.key_matches_taxid?(key, taxid)
      end.sort
    end

    def report_progress(step)
      Rails.logger.info("[regulatory] genome=#{@genome.accession_number} #{step}")
      return unless @job_id.present?

      Job.where(job_id: @job_id).update_all(current_step: step, updated_at: Time.current)
    end
  end
end
