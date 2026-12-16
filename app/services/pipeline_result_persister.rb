# Takes a PipelineResult JSON hash (from the FastAPI bioservice) and writes
# the contained Genome / Chromosome / Gene records into Postgres via ActiveRecord.
#
# As of the file-handoff refactor, the *reference genome* pipeline returns only
# artifact paths instead of an inline chromosome/gene payload — when the
# response carries `artifacts.chromosomes_jsonl` (or `genome_summary_json`)
# this class delegates to `PipelineArtifactIngester`, which streams the NDJSON
# files and runs the SQL counts.
#
# The legacy inline-payload path below is retained for `file_annotation` /
# `vcf_processing` which still embed their (much smaller) results directly in
# the HTTP response.
#
# Persistence is split across multiple transactions so that the UI's progress
# poller sees rows appear in stages rather than all-or-nothing at the end:
#
#   1. Genome row commits first.
#   2. Chromosomes commit next (single Chromosome.upsert_all per batch).
#   3. Genes commit last in batched insert_all calls.
#
# `current_step` on the Job row is updated before each stage so the front-end
# polling loop animates during persistence instead of stalling at 99%.
class PipelineResultPersister
  GENE_WHITELIST = (
    Gene.column_names - %w[id genome_id chromosome_id created_at updated_at]
  ).freeze

  GENE_BATCH_SIZE       = 5_000
  CHROMOSOME_BATCH_SIZE = 50

  def initialize(result)
    @result = result
    @job_id = result["job_id"]
  end

  def persist!
    if artifact_based?
      return PipelineArtifactIngester.new(@result).ingest!
    end

    genome_data = @result["genome"] || {}
    accession   = genome_data["accession_number"] || @result["accession"]
    return nil unless accession.present?

    chromosomes_data = Array(@result["chromosomes"])
    genes_data       = Array(@result["genes"])

    report_progress(98, "Saving genome row")
    genome = nil
    Genome.transaction do
      genome = upsert_genome!(accession, genome_data)
    end

    chrom_map = {}
    if chromosomes_data.any?
      report_progress(99, "Saving chromosomes (#{chromosomes_data.size})")
      Chromosome.transaction do
        chrom_map = upsert_chromosomes!(genome, chromosomes_data)
      end
    end

    if genes_data.any?
      Gene.transaction do
        upsert_genes!(genome, chrom_map, genes_data)
      end
    end

    # Mark complete only now that chromosomes and genes are in. A crash before
    # this leaves the row at its prior (non-complete) status, so the bulk
    # `annotate_incomplete` task re-picks it instead of treating it as done.
    if genome
      genome.update_column(:status, "complete")
      GenomeSuppression.retire_superseded_by(genome)
    end
    report_progress(100, "Complete")
    genome
  end

  private

  # The reference-genome pipeline returns artifact paths instead of inline
  # chromosome/gene payloads. We detect that by the presence of any of the new
  # artifact keys; if found, the artifact ingester takes over and the inline
  # path below is skipped entirely.
  def artifact_based?
    artifacts = @result["artifacts"] || {}
    %w[genome_summary_json chromosomes_jsonl genes_jsonl].any? do |key|
      path = artifacts[key]
      path.present? && File.exist?(path.to_s)
    end
  end

  # Update the `jobs` row that fronts this pipeline run so the front-end's
  # progress poller animates during persistence. Failures here are best-effort —
  # if the Job row was deleted out from under us we just log and continue,
  # because the persistence work itself is independent of progress tracking.
  def report_progress(percent, step)
    return unless @job_id.present?
    Job.where(job_id: @job_id).update_all(
      progress:     percent,
      current_step: step,
      updated_at:   Time.current
    )
  rescue StandardError => e
    Rails.logger.warn("PipelineResultPersister progress update failed: #{e.class}: #{e.message}")
  end

  # Columns persisted from the top-level `genome` payload returned by the
  # bioservice. Kept in sync with `GenomeSummaryPayload` in bioservice/schemas.py.
  GENOME_TOP_LEVEL_COLUMNS = %w[
    genome_name common_name species paired_accession message
    sequence_length chromosome_count
    genes protein_coding non_coding pseudogene other_genes
    adenine_count cytosine_count thymine_count guanine_count nucleotide_count
    organism_id
    cgview_json_path similarity_tsv_path sourmash_signature_path proteome_signature_path
  ].freeze

  # Columns persisted from the nested `genome.taxonomy` sub-hash.
  GENOME_TAXONOMY_COLUMNS = %w[
    kingdom phylum class_name order_name family genus species
    proteome_id taxon_mnemonic busco_score protein_count taxonomic_lineage
  ].freeze

  def upsert_genome!(accession, data)
    genome = Genome.find_or_initialize_by(accession_number: accession)

    assign_if_present(genome, data, GENOME_TOP_LEVEL_COLUMNS)

    taxonomy = (data["taxonomy"] || {})
    assign_if_present(genome, taxonomy, GENOME_TAXONOMY_COLUMNS)

    # status -> "complete" is set by persist! only after chromosomes/genes land.
    genome.save!
    genome
  end

  # Columns persisted from each `chromosomes[]` entry in the pipeline result.
  # Kept in sync with `ChromosomePayload` in bioservice/schemas.py.
  CHROMOSOME_COLUMNS = %w[
    sequence_length sequence
    adenine_count cytosine_count thymine_count guanine_count
  ].freeze

  # Bulk-upsert chromosomes via Postgres ON CONFLICT against the unique
  # `chr_accession` index. Returns a {chr_accession => id} map so the gene
  # insert can wire each gene to its chromosome row without an extra SELECT.
  def upsert_chromosomes!(genome, chromosomes)
    now = Time.current
    rows = chromosomes.filter_map do |chrom|
      acc = chrom["chr_accession"]
      next nil if acc.blank?

      row = {
        "chr_accession"    => acc,
        "genome_id"        => genome.id,
        "genome_accession" => genome.accession_number,
        "created_at"       => now,
        "updated_at"       => now
      }
      CHROMOSOME_COLUMNS.each do |col|
        next unless chrom.key?(col)
        val = chrom[col]
        next if val.nil?
        row[col] = val
      end
      row
    end

    return {} if rows.empty?

    rows.each_slice(CHROMOSOME_BATCH_SIZE) do |slice|
      Chromosome.upsert_all(slice, unique_by: :chr_accession)
    end

    Chromosome
      .where(chr_accession: rows.map { |r| r["chr_accession"] })
      .pluck(:chr_accession, :id)
      .to_h
  end

  def upsert_genes!(genome, chrom_map, genes)
    return if genes.empty?

    now = Time.current
    rows = genes.filter_map do |gene|
      chrom_acc     = gene["chromosome_accession"]
      chromosome_id = chrom_map[chrom_acc]

      base = {
        "genome_id"            => genome.id,
        "chromosome_id"        => chromosome_id,
        "genome_accession"     => genome.accession_number,
        "chromosome_accession" => chrom_acc,
        "created_at"           => now,
        "updated_at"           => now
      }

      whitelisted = gene.slice(*GENE_WHITELIST)
      extras      = (gene["extra"] || {}).slice(*GENE_WHITELIST)

      base.merge(whitelisted).merge(extras)
    end

    return if rows.empty?

    total    = rows.size
    inserted = 0
    rows.each_slice(GENE_BATCH_SIZE) do |slice|
      Gene.insert_all(slice)
      inserted += slice.size
      report_progress(99, "Saving genes (#{inserted}/#{total})")
    end
  end

  def assign_if_present(record, data, keys)
    column_names = record.class.column_names
    keys.each do |key|
      next unless data.key?(key)
      value = data[key]
      next if value.nil?

      # Prefer writing to the column directly. This avoids clashing with
      # has_many associations that share a name with a column (e.g. Genome#genes
      # is both a count column and a `has_many :genes` association).
      if column_names.include?(key)
        record.write_attribute(key, value)
      elsif record.respond_to?("#{key}=")
        record.public_send("#{key}=", value)
      end
    end
  end
end
