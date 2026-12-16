# Streams the `transcripts.jsonl` artifact written by the bioservice
# gene-structure pass into the `transcripts` table.
#
# Replace semantics (deliberately different from PipelineArtifactIngester's
# additive gene ingest): every transcript for the genome is deleted first, then
# the file is inserted. GFF3 feature IDs are not stable across annotation
# releases, so an additive upsert would silently accumulate two releases' worth
# of isoforms for the same gene. A full replace makes re-running the pass over
# an already-enriched genome the normal, safe operation.
#
# Each transcript is wired to its existing Gene row so the viewer's gene card
# and the exon track describe the same record. Matching prefers the locus
# (NCBI gene id and contig), then the transcript accession, then the NCBI gene
# id alone — never the GFF3 graph id.
#
# On success the artifact is deleted: the GFF3 and this NDJSON are both
# transient inputs, and nothing new is retained under `data/genomes/`.
class TranscriptArtifactIngester
  BATCH_SIZE = 5_000

  # Columns copied straight from the NDJSON record when present.
  DIRECT_COLUMNS = %w[
    chromosome_accession transcript_accession protein_accession
    ncbi_gene_id gene_symbol locus_tag transcript_gff_id gene_gff_id
    feature_type gene_biotype product start stop orientation
    exons cds utr5 utr3 cds_phases transl_table exon_count coding_start coding_stop
    pseudo partial is_representative tags
  ].freeze

  Result = Struct.new(
    :inserted, :skipped_no_gene, :skipped_no_chromosome, :duplicates,
    keyword_init: true
  )

  def initialize(genome, transcripts_path, job_id: nil)
    @genome = genome
    @path   = transcripts_path
    @job_id = job_id
  end

  def ingest!
    raise ArgumentError, "transcripts artifact missing: #{@path.inspect}" unless @path.present? && File.exist?(@path)

    chrom_map = @genome.chromosomes.pluck(:chr_accession, :id).to_h

    # Gene linkage maps. A gene row is one locus, (GeneID, contig), so that is
    # the key: a pseudoautosomal gene's X and Y transcripts belong to different
    # rows even though they share accessions. Rows not yet rebuilt per locus are
    # still reached through their transcript accession, then the GeneID alone.
    by_locus = {}
    by_ncbi_gene = {}
    @genome.genes.where.not(gene_id: nil).pluck(:gene_id, :chromosome_accession, :id).each do |ncbi, contig, id|
      by_locus["#{ncbi}|#{contig}"] ||= id
      by_ncbi_gene[ncbi.to_s] ||= id
    end
    by_transcript = @genome.genes
                           .where.not(transcript_accession: nil)
                           .pluck(:transcript_accession, :id).to_h

    result = Result.new(inserted: 0, skipped_no_gene: 0, skipped_no_chromosome: 0, duplicates: 0)
    seen_gff_ids = Set.new
    batch = []
    now   = Time.current

    flush = lambda do
      next if batch.empty?
      Transcript.insert_all(batch)
      result.inserted += batch.size
      report_progress("Saving transcripts (#{result.inserted})")
      batch.clear
    end

    Transcript.transaction do
      # Full replace — see the class comment.
      deleted = Transcript.where(genome_id: @genome.id).delete_all
      Rails.logger.info("TranscriptArtifactIngester: cleared #{deleted} existing transcripts for #{@genome.accession_number}") if deleted.positive?

      File.foreach(@path) do |line|
        line.strip!
        next if line.empty?

        record = JSON.parse(line)

        gff_id = record["transcript_gff_id"]
        if gff_id.blank? || !seen_gff_ids.add?(gff_id)
          result.duplicates += 1
          next
        end

        chrom_acc = record["chromosome_accession"]
        chromosome_id = chrom_map[chrom_acc]
        # Counted, not dropped silently: a transcript on a contig we never
        # persisted would be invisible in the viewer anyway.
        result.skipped_no_chromosome += 1 if chromosome_id.nil?

        gene_id = by_locus["#{record['ncbi_gene_id']}|#{chrom_acc}"] ||
                  by_transcript[record["transcript_accession"]] ||
                  by_ncbi_gene[record["ncbi_gene_id"].to_s]
        result.skipped_no_gene += 1 if gene_id.nil?

        row = record.slice(*DIRECT_COLUMNS).merge(
          "genome_id"        => @genome.id,
          "gene_id"          => gene_id,
          "chromosome_id"    => chromosome_id,
          "genome_accession" => @genome.accession_number,
          "created_at"       => now,
          "updated_at"       => now
        )
        # jsonb columns take the parsed arrays directly; `tags` is a text[].
        row["tags"] = Array(record["tags"])

        batch << row
        flush.call if batch.size >= BATCH_SIZE
      end
      flush.call
    end

    Rails.logger.info(
      "TranscriptArtifactIngester: #{@genome.accession_number} — " \
      "#{result.inserted} transcripts inserted, " \
      "#{result.skipped_no_gene} without a matching Gene row, " \
      "#{result.skipped_no_chromosome} without a matching Chromosome row, " \
      "#{result.duplicates} duplicate/blank GFF ids"
    )

    cleanup!
    result
  end

  private

  def report_progress(step)
    return unless @job_id.present?
    Job.where(job_id: @job_id).update_all(
      progress: 95, current_step: step, updated_at: Time.current
    )
  rescue StandardError => e
    Rails.logger.warn("TranscriptArtifactIngester progress update failed: #{e.class}: #{e.message}")
  end

  def cleanup!
    return unless File.exist?(@path)
    File.delete(@path)
  rescue StandardError => e
    Rails.logger.warn("TranscriptArtifactIngester cleanup failed for #{@path}: #{e.class}: #{e.message}")
  end
end
