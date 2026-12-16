# Tier 1 ClinVar enrichment from NCBI's variant_summary.txt.
#
# variant_summary.txt is the pre-flattened, tab-delimited summary that already
# carries split classifications, ontology-coded conditions, submitter counts and
# cross-references — one row per (AlleleID x Assembly). We read only the GRCh38
# rows and bulk-upsert them onto the existing clinvar_variants (keyed by
# variation_id), enriching the columns added in EnrichClinvarVariantsTier1 while
# leaving the VCF-sourced core columns untouched on existing rows.
#
# Source: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz

require "csv"
require "zlib"

namespace :clinvar do
  SUMMARY_BATCH_SIZE        = 5_000
  SUMMARY_PROGRESS_INTERVAL = 200_000

  desc "Enrich clinvar_variants (GRCh38) from variant_summary.txt[.gz]. " \
       "FILE=/path/to/variant_summary.txt [RELEASE_DATE=YYYY-MM-DD]"
  task enrich_from_summary: :environment do
    file_path = ENV["FILE"] || abort("Missing FILE=/path/to/variant_summary.txt[.gz]")
    abort("Not found: #{file_path}") unless File.file?(file_path)

    release_date =
      if ENV["RELEASE_DATE"].present?
        Date.parse(ENV["RELEASE_DATE"]) rescue abort("Invalid RELEASE_DATE (expected YYYY-MM-DD)")
      end

    puts "Enriching clinvar_variants (GRCh38) from #{file_path}"
    puts "Source release date: #{release_date || '(none)'}"

    started = Time.now
    total = mapped = skipped = 0
    batch = []

    io =
      if file_path.end_with?(".gz")
        Zlib::GzipReader.open(file_path)
      else
        File.open(file_path, "r")
      end

    begin
      # NCBI's TSV is not RFC-4180 quoted; disable quote handling so embedded
      # double-quotes in free-text descriptions don't break parsing.
      csv = CSV.new(io, col_sep: "\t", headers: true, quote_char: "\x00", liberal_parsing: true)

      csv.each do |csv_row|
        total += 1
        row = ClinvarSummaryMapper.row(csv_row, release_date: release_date)
        if row.nil?
          skipped += 1
        else
          batch << row
          mapped += 1
        end

        if batch.size >= SUMMARY_BATCH_SIZE
          flush_summary_batch(batch)
          batch.clear
        end

        if (total % SUMMARY_PROGRESS_INTERVAL).zero?
          elapsed = Time.now - started
          rate = elapsed.positive? ? total / elapsed : 0
          puts "  Read #{format('%d', total)} rows " \
               "(mapped #{mapped}, skipped #{skipped}, #{format('%.0f', rate)}/sec)"
        end
      end

      flush_summary_batch(batch) if batch.any?
    ensure
      io.close
    end

    elapsed = Time.now - started
    puts "---"
    puts "Enrichment complete in #{format('%.1fs', elapsed)}:"
    puts "  Rows read:       #{total}"
    puts "  Rows mapped:     #{mapped}  (GRCh38 with VCF coordinates)"
    puts "  Rows skipped:    #{skipped} (other assembly / no VCF coords)"
    puts "  Table total now: #{ClinvarVariant.count}"
  end
end

# Upsert one batch: insert brand-new variants in full, but only overwrite the
# enrichment columns on rows that already exist (conflict on variation_id).
#
# A single variation_id can appear on multiple rows for GRCh38 — these are
# pseudoautosomal-region (PAR) variants placed on both X (NC_000023) and Y
# (NC_000024), so the rows differ only in chrom/pos while the enrichment payload
# is identical. clinvar_variants has a UNIQUE index on variation_id (one row per
# variation), and Postgres rejects an ON CONFLICT DO UPDATE that would touch the
# same row twice in one statement (PG::CardinalityViolation). We therefore
# de-duplicate by variation_id, keeping the FIRST occurrence (the X placement,
# which precedes Y in the file) as the canonical coordinates for any new insert.
def flush_summary_batch(batch)
  deduped = batch.each_with_object({}) { |row, acc| acc[row[:variation_id]] ||= row }.values

  ClinvarVariant.upsert_all(
    deduped,
    unique_by: :index_clinvar_variants_on_variation_id,
    update_only: ClinvarSummaryMapper::UPDATE_COLUMNS
  )
end
