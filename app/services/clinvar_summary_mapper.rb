# Maps a single row of NCBI's `variant_summary.txt` (tab-delimited) into a hash
# suitable for `ClinvarVariant.upsert_all`. Only GRCh38 rows that carry valid
# VCF coordinates (PositionVCF / ReferenceAlleleVCF / AlternateAlleleVCF) are
# mappable; everything else returns nil and is skipped by the caller.
#
# Enrichment vs. import:
#   * The VCF pipeline (lib/tasks/clinvar.rake) remains authoritative for the
#     core columns (chrom/pos/ref/alt/clinical_significance) on existing rows —
#     those are supplied here only so brand-new rows can be inserted, and are
#     excluded from UPDATE_COLUMNS so they are never overwritten on conflict.
#   * The columns in UPDATE_COLUMNS are the actual "enrichment" payload.
#
# Field layout reference (variant_summary.txt header):
#   AlleleID Type Name GeneID GeneSymbol HGNC_ID ClinicalSignificance ClinSigSimple
#   LastEvaluated RS#(dbSNP) nsv/esv(dbVar) RCVaccession PhenotypeIDS PhenotypeList
#   Origin OriginSimple Assembly ChromosomeAccession Chromosome Start Stop
#   ReferenceAllele AlternateAllele Cytogenetic ReviewStatus NumberSubmitters
#   Guidelines TestedInGTR OtherIDs SubmitterCategories VariationID PositionVCF
#   ReferenceAlleleVCF AlternateAlleleVCF SomaticClinicalImpact ... Oncogenicity ...
#   SCVsForAggregateGermlineClassification ...
class ClinvarSummaryMapper
  GRCH38 = "GRCh38"

  # Sentinel strings NCBI uses for "no value" in scalar/id fields.
  NULL_TOKENS = ["", "-", "na", "n/a"].freeze

  # Columns updated on existing rows (conflict target is variation_id).
  # Deliberately excludes chrom/pos/ref/alt/clinical_significance/variation_id so
  # the VCF-sourced core data is preserved; those are only used on INSERT.
  # `updated_at` is intentionally omitted: upsert_all auto-manages it via
  # record_timestamps, and listing it here would assign the column twice in the
  # ON CONFLICT DO UPDATE SET clause (PG::SyntaxError).
  UPDATE_COLUMNS = %i[
    gene_symbol gene_id hgnc_id
    germline_classification clin_sig_simple somatic_clinical_impact
    oncogenicity_classification last_evaluated number_submitters
    rcv_accessions clingen_allele_id omim_ids scv_ids conditions
    source_release_date
  ].freeze

  def self.row(csv_row, release_date: nil, now: Time.current)
    new(csv_row, release_date: release_date, now: now).to_h
  end

  def initialize(csv_row, release_date:, now:)
    @r = csv_row
    @release_date = release_date
    @now = now
  end

  # Returns the upsert hash, or nil when the row is not a GRCh38 simple allele
  # with usable VCF coordinates.
  def to_h
    return nil unless field("Assembly") == GRCH38

    variation_id = int(field("VariationID"))
    pos = int(field("PositionVCF"))
    ref = clean(field("ReferenceAlleleVCF"))
    alt = clean(field("AlternateAlleleVCF"))
    return nil unless variation_id && pos&.positive? && ref && alt

    {
      # --- core (insert-only; preserved on conflict) ---
      variation_id:                variation_id,
      chrom:                       normalize_chrom(field("Chromosome")),
      pos:                         pos,
      ref:                         ref,
      alt:                         alt,
      clinical_significance:       clean(field("ClinicalSignificance")) || "",
      imported_at:                 @now,
      created_at:                  @now,
      # --- enrichment payload (UPDATE_COLUMNS) ---
      gene_symbol:                 clean(field("GeneSymbol")),
      gene_id:                     int(field("GeneID")),
      hgnc_id:                     clean(field("HGNC_ID")),
      germline_classification:     clean(field("ClinicalSignificance")),
      clin_sig_simple:             int(field("ClinSigSimple")),
      somatic_clinical_impact:     clean(field("SomaticClinicalImpact")),
      oncogenicity_classification: clean(field("Oncogenicity")),
      last_evaluated:              parse_date(field("LastEvaluated")),
      number_submitters:           int(field("NumberSubmitters")),
      rcv_accessions:              split_pipe(field("RCVaccession")),
      clingen_allele_id:           clingen_allele_id(field("OtherIDs")),
      omim_ids:                    omim_ids(field("OtherIDs")),
      scv_ids:                     split_pipe(field("SCVsForAggregateGermlineClassification")),
      conditions:                  conditions,
      source_release_date:         @release_date,
      updated_at:                  @now
    }
  end

  private

  # CSV::Row from the headered parse; tolerate the leading "#" on the first
  # header ("#AlleleID") by never relying on it.
  def field(name)
    @r[name]
  end

  def clean(value)
    return nil if value.nil?

    stripped = value.strip
    NULL_TOKENS.include?(stripped.downcase) ? nil : stripped
  end

  def int(value)
    v = clean(value)
    return nil unless v

    Integer(v, 10)
  rescue ArgumentError
    nil
  end

  # variant_summary dates look like "Dec 17, 2024"; "-" when absent.
  def parse_date(value)
    v = clean(value)
    return nil unless v

    Date.parse(v)
  rescue Date::Error, ArgumentError
    nil
  end

  def normalize_chrom(chrom)
    c = chrom.to_s.strip
    return c if c.start_with?("chr")
    return "chrM" if c == "MT"

    "chr#{c}"
  end

  # "RCV000000012|RCV005255549" -> ["RCV000000012", "RCV005255549"]
  def split_pipe(value)
    v = clean(value)
    return [] unless v

    v.split("|").map(&:strip).reject(&:empty?).uniq
  end

  # OtherIDs: "ClinGen:CA215070,OMIM:613653.0001"
  def other_ids(value)
    v = clean(value)
    return [] unless v

    v.split(",").filter_map do |token|
      db, id = token.split(":", 2)
      next if db.nil? || id.nil?

      [db.strip, id.strip]
    end
  end

  def clingen_allele_id(value)
    other_ids(value).find { |db, _id| db.casecmp?("ClinGen") }&.last
  end

  def omim_ids(value)
    other_ids(value).select { |db, _id| db.casecmp?("OMIM") }.map(&:last).uniq
  end

  # Zip PhenotypeList (names, "|"-separated) with PhenotypeIDS (id groups, also
  # "|"-separated; each group is ","-separated "DB:ID" tokens). Empty groups
  # (the "||" case) yield a condition with no xrefs.
  def conditions
    names = split_phenotype(field("PhenotypeList"))
    id_groups = split_phenotype(field("PhenotypeIDS"))
    count = [names.size, id_groups.size].max
    return [] if count.zero?

    (0...count).filter_map do |i|
      name = names[i]
      xrefs = parse_xref_group(id_groups[i])
      next if name.nil? && xrefs.empty?

      { "name" => name, "xrefs" => xrefs }
    end
  end

  # Split on "|" but keep empty slots so names and id groups stay index-aligned.
  def split_phenotype(value)
    return [] if value.nil?

    stripped = value.strip
    return [] if stripped.empty? || stripped == "-"

    stripped.split("|", -1).map do |part|
      p = part.strip
      p.empty? ? nil : p
    end
  end

  # "MONDO:MONDO:0013342,MedGen:C3150901" ->
  #   [{ "db" => "MONDO", "id" => "MONDO:0013342" }, { "db" => "MedGen", "id" => "C3150901" }]
  def parse_xref_group(group)
    return [] if group.nil?

    group.split(",").filter_map do |token|
      db, id = token.split(":", 2)
      next if db.nil? || id.nil?

      db = db.strip
      id = id.strip
      next if db.empty? || id.empty?

      { "db" => db, "id" => id }
    end
  end
end
