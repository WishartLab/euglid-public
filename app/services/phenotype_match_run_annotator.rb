# Writes, per allele, whether the patient's own phenotype overlaps what that
# allele's gene is known to cause.
#
# Its own stage rather than a branch of GeneEvidenceRunAnnotator, for two reasons.
# It answers for copy-number calls too — which carry `cnv_gene_symbols` and never
# get a gene-evidence summary — and it is the one stage whose input comes from the
# submitter rather than from a catalog, so a run with no phenotype should record a
# clean skip naming that, not a gene-evidence receipt with a quiet gap in it.
#
# Runs after gene evidence and before both suggesters, because ACMG PP4 and
# ClinGen section 5 read what it writes.
class PhenotypeMatchRunAnnotator < RunAnnotator
  FIELDS = %w[phenotype_match].freeze
  BATCH_SIZE = Integer(ENV.fetch("PHENOTYPE_MATCH_BATCH_SIZE", 5_000))

  GENE_KEYS = %w[gene_symbol dbnsfp_gene_symbol pext_gene_symbol clinvar_gene_symbol].freeze
  # A CNV's genes from the structural source; an insertion, inversion or
  # breakend's from AnnotSV, which runs earlier (StructuralRunAnnotator).
  SPANNED_GENE_KEYS = %w[cnv_gene_symbols sv_gene_symbols].freeze

  def initialize(run, batch_size: BATCH_SIZE, **options)
    super(run, **options)
    @batch_size = batch_size
  end

  def annotate!
    started = Time.current
    matcher = PhenotypeMatch.for_terms(run.phenotype_terms)
    if matcher.nil?
      raise PreflightError,
            "run #{run.id} carries no phenotype terms — nobody recorded what this " \
            "patient has, so no gene can be said to explain it. Submit HPO terms " \
            "with the file, or set them with `rake variants:phenotype RUN=#{run.id} " \
            "TERMS=HP:0001250,...`."
    end
    unless matcher.loaded?
      raise PreflightError,
            "no HPO gene-phenotype annotations loaded — run " \
            "`rake annotations:load_knowledge SOURCES=hpo_gene_phenotype` first."
    end

    retract_run_fields!(FIELDS)
    processed = 0
    matched = 0

    each_batch do |records|
      patches = {}
      records.each do |record|
        symbols = gene_symbols(record.payload)
        next if symbols.empty?

        processed += 1
        hit = matcher.match(symbols)
        matched += 1 if hit
        # nil is written, not skipped. An allele whose gene was checked against the
        # patient's phenotype and did not overlap is a different fact from one
        # nobody checked, and PP4 reports the two differently.
        patches[record.allele_id] = { "phenotype_match" => hit&.to_payload }
      end
      writer.merge!(patches)
    end

    publish_available_fields!(FIELDS)
    receipt(
      processed: processed, matched: matched, fields: FIELDS, started: started,
      "storage" => "postgresql:reference_evidence_records",
      "seed_terms" => matcher.seeds,
      # The closure size is the number that explains a surprising match count, and
      # it is the first thing to look at when one arrives. 8 seeds expanding to 552
      # terms is why a gene nobody typed a term for came back matching.
      "terms_in_closure" => matcher.closure.size
    )
  end

  private

  # A sequence variant carries one gene; a CNV spans many and its symbols arrive
  # as a comma-joined string from the structural source.
  def gene_symbols(payload)
    single = GENE_KEYS.filter_map { |key| payload[key].presence }.first
    list = SPANNED_GENE_KEYS.flat_map do |key|
      spanned = payload[key]
      spanned.is_a?(Array) ? spanned : spanned.to_s.split(/[,;]/)
    end
    ([ single ] + list).filter_map { |s| s.to_s.strip.presence }.uniq
  end

  def each_batch
    last_id = 0

    loop do
      records = enrichment_scope(
        AlleleAnnotation
          .select("allele_annotations.allele_id, allele_annotations.payload")
          # enrichment_scope narrows to the cascade's survivors by predicating on
          # run_variants, so the join has to be here for it to have anything to
          # predicate on.
          .joins("JOIN run_variants ON run_variants.allele_id = allele_annotations.allele_id " \
                 "AND run_variants.analysis_run_id = allele_annotations.analysis_run_id")
          .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
      ).where("allele_annotations.allele_id > ?", last_id)
       .order(:allele_id)
       .limit(@batch_size)
       .to_a
      break if records.empty?

      yield records
      last_id = records.last.allele_id
      break if records.size < @batch_size
    end
  end
end
