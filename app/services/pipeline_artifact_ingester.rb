# Streams the per-genome NDJSON / JSON artifacts the bioservice writes to the
# shared filesystem, bulk-upserts them into Postgres, and runs SQL UPDATEs that
# compute per-chromosome A/C/T/G, per-protein Cys/Met/Trp/Tyr ratios, and
# whole-genome aggregates directly against the freshly-loaded sequences.
#
# The bioservice no longer carries the chromosome / gene payload across HTTP —
# it just hands back filesystem paths. We read each `.jsonl` line-by-line,
# accumulate small batches in RAM, and call `upsert_all` / `insert_all` so the
# remote Postgres only sees a handful of statements per stage.
#
# Genes and transcripts are the gene-record pass's (bioservice
# pipelines/gene_records.py): `genes.jsonl` goes through GeneRecordIngester,
# one row per locus, and `transcripts.jsonl` through TranscriptArtifactIngester.
#
# Cleanup: on a successful run, `chromosomes.jsonl`, `genes.jsonl`,
# `transcripts.jsonl` and `genome_summary.json` are deleted from the artifact
# dir. The persistent artifacts (cgview.json.gz, similarity.tsv, genome.sig)
# are left in place.
class PipelineArtifactIngester
  GENOME_TOP_LEVEL_COLUMNS = %w[
    genome_name common_name species paired_accession message
    sequence_length chromosome_count
    genes protein_coding non_coding pseudogene other_genes
    organism_id
    cgview_json_path similarity_tsv_path sourmash_signature_path proteome_signature_path
    reference_fasta_path reference_fai_path reference_fasta_md5
    assembly_stats assembly_info annotation_info annotation_release
  ].freeze

  GENOME_TAXONOMY_COLUMNS = %w[
    kingdom phylum class_name order_name family genus species
    proteome_id taxon_mnemonic busco_score protein_count taxonomic_lineage
  ].freeze

  # Fields copied from a chromosomes.jsonl record onto the Chromosome row.
  #
  # Filtered against the table because `sequence` is conditional: the 2026-07-21
  # migration dropped it in favour of the per-genome reference FASTA, but the de
  # novo pipeline still hands over assembled contigs inline, and a database that
  # has not run that migration still has somewhere to put them. Assigning a
  # column that no longer exists raises ActiveModel::MissingAttributeError, so
  # whatever the producer sends, only real columns are written.
  CHROMOSOME_COLUMNS = (%w[
    sequence_length sequence
    adenine_count cytosine_count thymine_count guanine_count
    name ucsc_name genbank_accession role assembly_unit molecule_type
  ] & Chromosome.column_names).freeze

  # The per-contig tallies the producer counted while it held the sequence.
  # Their presence is what tells `recompute_chromosome_counts!` it has nothing
  # left to count in SQL.
  CHROMOSOME_COUNT_COLUMNS = %w[
    adenine_count cytosine_count thymine_count guanine_count
  ].freeze

  def initialize(result)
    @result    = result
    @job_id    = result["job_id"]
    @artifacts = result["artifacts"] || {}
    @genome_summary_path = @artifacts["genome_summary_json"]
    @chromosomes_path    = @artifacts["chromosomes_jsonl"]
    @genes_path          = @artifacts["genes_jsonl"]
    @transcripts_path    = @artifacts["transcripts_jsonl"]
  end

  def ingest!
    accession = (@result["genome"] || {})["accession_number"] || @result["accession"]
    raise ArgumentError, "Pipeline result has no accession" unless accession.present?
    unless @genome_summary_path && File.exist?(@genome_summary_path)
      raise ArgumentError, "genome_summary_json artifact missing or unreadable: #{@genome_summary_path.inspect}"
    end

    genome_data = read_genome_summary
    accession   = genome_data["accession_number"] || accession
    ReferenceGenomeIntegrity.validate_artifacts!(genome_data, @artifacts)

    # NCBI's annotation gene counts (genes/protein_coding/non_coding/pseudogene/
    # other_genes) are carried in the summary and are authoritative. They're
    # only absent (total 0) for de novo / GenBank-only genomes, where we fall
    # back to bucketing the persisted rows below.
    @summary_gene_total = genome_data["genes"].to_i

    report_progress(98, "Saving genome row")
    genome = nil
    Genome.transaction do
      genome = upsert_genome!(accession, genome_data)
    end

    chrom_count = 0
    if @chromosomes_path && File.exist?(@chromosomes_path)
      chrom_count = ingest_chromosomes!(genome)
      recompute_chromosome_counts!(genome) if chrom_count.positive?
    end

    gene_count = 0
    if @genes_path && File.exist?(@genes_path)
      report_progress(99, "Saving genes")
      gene_count = GeneRecordIngester.new(genome, @genes_path).ingest!.upserted
      # NCBI's annotation counts (assigned from the summary in upsert_genome!)
      # win when present. Only bucket from rows when NCBI gave us nothing (de
      # novo / GenBank-only: summary gene total is 0).
      recompute_gene_type_buckets!(genome) if gene_count.positive? && !@summary_gene_total.positive?
    end

    if @transcripts_path && File.exist?(@transcripts_path)
      report_progress(99, "Saving transcripts")
      TranscriptArtifactIngester.new(genome, @transcripts_path, job_id: @job_id).ingest!
    end

    ReferenceGenomeIntegrity.new(genome).validate_database!

    # Mark complete only now that chromosomes and genes are in. A crash before
    # this leaves the row at its prior (non-complete) status, so the bulk
    # `annotate_incomplete` task re-picks it instead of treating it as done.
    genome.update_column(:status, "complete")
    # An older assembly waiting on this one (genomes:sync_reference_list) retires now.
    GenomeSuppression.retire_superseded_by(genome)
    cleanup_artifacts!
    report_progress(100, "Complete")
    genome
  rescue StandardError => e
    if genome&.persisted?
      genome.update_columns(status: "failed", message: "Reference ingestion failed: #{e.message}".truncate(1000), updated_at: Time.current)
    end
    raise
  end

  private

  def report_progress(percent, step)
    return unless @job_id.present?
    Job.where(job_id: @job_id).update_all(
      progress:     percent,
      current_step: step,
      updated_at:   Time.current
    )
  rescue StandardError => e
    Rails.logger.warn("PipelineArtifactIngester progress update failed: #{e.class}: #{e.message}")
  end

  def read_genome_summary
    JSON.parse(File.read(@genome_summary_path))
  end

  def upsert_genome!(accession, data)
    genome = Genome.find_or_initialize_by(accession_number: accession)
    assign_if_present(genome, data, GENOME_TOP_LEVEL_COLUMNS)
    taxonomy = data["taxonomy"] || {}
    assign_if_present(genome, taxonomy, GENOME_TAXONOMY_COLUMNS)
    # status -> "complete" is set by ingest! only after chromosomes/genes land.
    genome.status = "building"
    genome.save!
    genome
  end

  # Streams chromosomes.jsonl line-by-line and persists each row with
  # `find_or_initialize_by + save!` so the chromosome's `sequence` column
  # is shipped to Postgres as a *bind parameter* rather than inlined into
  # the SQL text. `upsert_all` builds a literal `VALUES (...)` string and
  # for the human genome that single statement runs to multiple GB of
  # nucleotides, which exceeds what libpq can allocate for its output
  # buffer (PG::UnableToSend). One round-trip per chromosome is fine —
  # genomes have at most a few dozen rows to upsert here.
  def ingest_chromosomes!(genome)
    total = 0
    accessions = []
    @chromosome_counts_persisted = true

    Chromosome.transaction do
      File.foreach(@chromosomes_path) do |line|
        line.strip!
        next if line.empty?

        chrom = JSON.parse(line)
        acc   = chrom["chr_accession"]
        next if acc.blank?

        record = Chromosome.find_or_initialize_by(chr_accession: acc)
        record.genome_id        = genome.id
        record.genome_accession = genome.accession_number
        CHROMOSOME_COLUMNS.each do |col|
          val = chrom[col]
          record.write_attribute(col, val) unless val.nil?
        end
        record.save!
        accessions << acc

        @chromosome_counts_persisted &&= CHROMOSOME_COUNT_COLUMNS.all? { |col| chrom[col].present? }

        total += 1
        report_progress(99, "Saving chromosomes (#{total})")
      end
      # A rebuild replaces the current set. Detach retired/alias rows rather
      # than deleting them: historical variant calls may still reference them.
      genome.chromosomes.where.not(chr_accession: accessions)
            .update_all(genome_id: nil, genome_accession: nil, updated_at: Time.current)
    end

    total
  end

  # Per-chromosome A/C/T/G + sequence_length, then aggregate to the Genome row.
  # Postgres scans its own column rather than shipping the sequence back to the
  # application — by the same token, neither this Rails process nor the bio
  # process ever holds the full sequence in RAM purely to count letters.
  #
  # We use `LENGTH(seq) - LENGTH(REPLACE(seq, 'A', ''))` rather than a regex
  # because for human chr1 (~250 MB) every regex pass would build a 250 MB
  # intermediate string, four times per chromosome. REPLACE is single-pass
  # and doesn't materialise the stripped string twice in working memory.
  #
  # (All of which applies only on the legacy path below — the reference pipeline
  # counts each contig in Python now, so nothing here touches a sequence.)
  #
  # We must NOT wrap the column in UPPER() to fold soft-masked (lowercase)
  # bases: in a UTF-8 database UPPER() first widens the whole value into a
  # 4-byte-per-character pg_wchar buffer, so a ~460 Mbp chromosome needs
  # ~1.85 GB for that transient alone — past Postgres's 1 GB MaxAllocSize cap,
  # which surfaces as `PG::InternalError: invalid memory alloc request size`.
  # Counting the upper- and lower-case bases with nested REPLACE never widens
  # and never exceeds the input size, so it stays well under the cap.
  def recompute_chromosome_counts!(genome)
    # Only when the producer didn't count for us, and there is still a column to
    # count from. The reference pipeline now tallies each contig in the worker
    # that read it off disk, which is the only place the bases exist at all once
    # `chromosomes.sequence` is dropped; this SQL remains for the de novo
    # pipeline's inline contigs on a database that still has the column.
    if !@chromosome_counts_persisted && Chromosome.column_names.include?("sequence")
      report_progress(99, "Computing chromosome A/C/T/G")
      sql = <<~SQL.squish
        UPDATE chromosomes SET
          adenine_count   = LENGTH(sequence) - LENGTH(REPLACE(REPLACE(sequence, 'A', ''), 'a', '')),
          cytosine_count  = LENGTH(sequence) - LENGTH(REPLACE(REPLACE(sequence, 'C', ''), 'c', '')),
          thymine_count   = LENGTH(sequence) - LENGTH(REPLACE(REPLACE(sequence, 'T', ''), 't', '')),
          guanine_count   = LENGTH(sequence) - LENGTH(REPLACE(REPLACE(sequence, 'G', ''), 'g', '')),
          sequence_length = LENGTH(sequence),
          updated_at      = NOW()
        WHERE genome_id = $1 AND sequence IS NOT NULL
      SQL
      ActiveRecord::Base.connection.exec_update(sql, "ChromosomeCountUpdate", [ genome.id ])
    end

    report_progress(99, "Aggregating genome A/C/T/G")
    aggregate_sql = <<~SQL.squish
      UPDATE genomes g
         SET nucleotide_count = GREATEST(t.total_length - t.total_a - t.total_c - t.total_g - t.total_t, 0),
             adenine_count    = t.total_a,
             cytosine_count   = t.total_c,
             guanine_count    = t.total_g,
             thymine_count    = t.total_t,
             sequence_length  = t.total_length::text,
             chromosome_count = t.chr_count,
             updated_at       = NOW()
        FROM (
          SELECT
            COALESCE(COUNT(*),                 0) AS chr_count,
            COALESCE(SUM(sequence_length),     0) AS total_length,
            COALESCE(SUM(adenine_count),       0) AS total_a,
            COALESCE(SUM(cytosine_count),      0) AS total_c,
            COALESCE(SUM(guanine_count),       0) AS total_g,
            COALESCE(SUM(thymine_count),       0) AS total_t
            FROM chromosomes
           WHERE genome_id = $1
        ) t
       WHERE g.id = $1
    SQL
    ActiveRecord::Base.connection.exec_update(aggregate_sql, "GenomeATCGAggregate", [ genome.id ])
  end

  # Fallback gene-type counts: bucket the persisted Gene rows into the five
  # count columns. Only used when NCBI's annotation stats weren't available in
  # the summary (de novo / GenBank-only genomes). For NCBI-annotated genomes the
  # counts come straight from annotation_info.stats.gene_counts instead, because
  # row-counting drops pseudogenes and most non-coding genes (no product summary)
  # and would badly undercount them.
  def recompute_gene_type_buckets!(genome)
    report_progress(99, "Computing gene-type buckets")
    scope = Gene.where(genome_id: genome.id)
    total = scope.count

    pc     = scope.where("UPPER(gene_type) = ?", "PROTEIN_CODING").count
    pseudo = scope.where("UPPER(gene_type) IN (?)", %w[PSEUDOGENE PSEUDOGENES]).count
    nc     = scope.where(
      "UPPER(gene_type) IN (?)",
      %w[NON_CODING NCRNA TRNA RRNA MIRNA SNRNA SNORNA SCRNA MISC_RNA LNCRNA ANTISENSE_RNA]
    ).count
    other  = [ total - pc - pseudo - nc, 0 ].max

    # write_attribute (not update!): `Genome#genes=` is shadowed by the
    # has_many :genes association setter, which chokes on an Integer.
    cols = Genome.column_names
    {
      genes:          total,
      protein_coding: pc,
      non_coding:     nc,
      pseudogene:     pseudo,
      other_genes:    other
    }.each do |k, v|
      genome.write_attribute(k, v) if cols.include?(k.to_s)
    end
    genome.save!
  end

  def cleanup_artifacts!
    [ @chromosomes_path, @genes_path, @transcripts_path, @genome_summary_path ].each do |path|
      next if path.blank?
      next unless File.exist?(path)
      File.delete(path)
    rescue StandardError => e
      Rails.logger.warn("PipelineArtifactIngester cleanup failed for #{path}: #{e.class}: #{e.message}")
    end
  end

  def assign_if_present(record, data, keys)
    column_names = record.class.column_names
    keys.each do |key|
      next unless data.key?(key)
      value = data[key]
      next if value.nil?
      if column_names.include?(key)
        record.write_attribute(key, value)
      elsif record.respond_to?("#{key}=")
        record.public_send("#{key}=", value)
      end
    end
  end
end
