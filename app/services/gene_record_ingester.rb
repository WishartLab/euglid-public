# Streams `genes.jsonl` from the gene-record pass (bioservice
# pipelines/gene_records.py) into `genes`: one row per locus, keyed on
# (genome_id, chromosome_accession, gene_id).
#
# The file is the whole of the genome's gene set, so this is a rebuild, not an
# addition. Every record is upserted on the locus key, overwriting every column
# it carries, and any row of the genome the file did not produce is retired
# through GeneRowRetirement: a duplicate, a row on a contig the assembly does
# not have, a product-report row for a GeneID the annotation now places
# elsewhere. What points at a retired row moves to the row for the same GeneID
# when there is one.
#
# One transaction per genome, so a failure leaves the rows it had.
class GeneRecordIngester
  BATCH_SIZE = 2_000 # rows carry mRNA and protein sequences

  # Everything the record may set. The locus key and the genome's identity come
  # from here, not from the file.
  COLUMNS = (Gene.column_names - %w[id genome_id chromosome_id genome_accession created_at updated_at]).freeze
  UNIQUE_BY = :index_genes_on_genome_contig_gene_id

  Result = Struct.new(:upserted, :inserted, :retired, :repointed_to_replacement, :skipped_no_chromosome,
                      :skipped_no_gene_id, :skipped_duplicate_locus, keyword_init: true)

  def initialize(genome, genes_path)
    @genome = genome
    @path   = genes_path
  end

  def ingest!
    raise ArgumentError, "genes artifact missing: #{@path.inspect}" unless @path.present? && File.exist?(@path)

    chrom_map = @genome.chromosomes.pluck(:chr_accession, :id).to_h
    result = Result.new(upserted: 0, inserted: 0, retired: 0, repointed_to_replacement: 0,
                        skipped_no_chromosome: 0, skipped_no_gene_id: 0, skipped_duplicate_locus: 0)
    kept = {} # row id => GeneID
    seen = Set.new # [contig, GeneID] already in the file
    batch = []

    flush = lambda do
      next if batch.empty?
      returned = Gene.upsert_all(batch, unique_by: UNIQUE_BY, record_timestamps: true,
                                        returning: Arel.sql("id, gene_id, (xmax = 0) AS inserted"))
      returned.rows.each do |id, gene_id, inserted|
        kept[id.to_i] = gene_id.to_i
        result.inserted += 1 if [ true, "t" ].include?(inserted)
      end
      result.upserted += batch.size
      batch.clear
    end

    Gene.transaction do
      File.foreach(@path) do |line|
        line = line.strip
        next if line.empty?

        record = JSON.parse(line)
        if record["gene_id"].blank?
          result.skipped_no_gene_id += 1
          next
        end
        chromosome_id = chrom_map[record["chromosome_accession"]]
        if chromosome_id.nil?
          # The pass was given this genome's contigs, so a record elsewhere
          # means the contigs changed under it; not stored rather than orphaned.
          result.skipped_no_chromosome += 1
          next
        end

        # The pass merges a gene annotated in parts on one contig into one
        # locus. Should a second record for a locus still arrive, the first
        # stands: two in one upsert batch would fail the whole genome.
        unless seen.add?([ record["chromosome_accession"], record["gene_id"].to_i ])
          result.skipped_duplicate_locus += 1
          next
        end

        batch << record.slice(*COLUMNS).merge(
          "genome_id" => @genome.id,
          "genome_accession" => @genome.accession_number,
          "chromosome_id" => chromosome_id
        )
        flush.call if batch.size >= BATCH_SIZE
      end
      flush.call

      retire_stale_rows!(kept, result)
      GeneProteinRatios.recompute!(@genome.id)
    end

    cleanup!
    result
  end

  private

  # Every row of the genome this file did not produce, mapped to the kept row
  # with the same GeneID (any contig) when there is one.
  def retire_stale_rows!(kept, result)
    replacement = {}
    kept.each { |id, gene_id| replacement[gene_id] ||= id }

    mapping = {}
    Gene.where(genome_id: @genome.id).pluck(:id, :gene_id).each do |id, gene_id|
      next if kept.key?(id)
      mapping[id] = replacement[gene_id]
    end
    retirement = GeneRowRetirement.retire!(mapping)
    result.retired = retirement.deleted
    result.repointed_to_replacement = mapping.values.count(&:present?)
  end

  def cleanup!
    File.delete(@path) if @path.present? && File.exist?(@path)
  rescue StandardError => e
    Rails.logger.warn("GeneRecordIngester could not remove #{@path}: #{e.class}: #{e.message}")
  end
end
