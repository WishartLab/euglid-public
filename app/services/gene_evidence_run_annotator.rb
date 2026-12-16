# Adds compact gene-level evidence summaries after consequence annotation has
# established a gene symbol. Full reference rows remain relational; the matched
# term names, counts, classifications, inheritance, and disease links needed by
# the result page are copied into the run-scoped allele payload.
class GeneEvidenceRunAnnotator < RunAnnotator
  DIRECT_SOURCES = %w[
    hpo_gene_phenotype hpo_gene_disease gencc clingen_validity clingen_dosage
    g2p cgd gnomad_constraint
  ].freeze

  # gnomad_lof_curation is loaded and required, but deliberately not a DIRECT_SOURCE.
  # Every other source here is a statement about a gene; this one is a statement
  # about a single variant — gnomAD curators looked at this exact allele and decided
  # whether it really destroys the protein. Attaching it by gene symbol, as the gene
  # summary would, turns "this variant is Not LoF" into "some variant in this gene is
  # Not LoF", which is the fact PVS1 must not act on.
  REQUIRED_SOURCES = (DIRECT_SOURCES + %w[hpo_disease_phenotype gnomad_lof_curation]).freeze

  # Summarised like a DIRECT_SOURCE when loaded, and not required. OMIM is
  # licensed (OmimGenemap): a host without the download runs this stage as before,
  # the receipt says OMIM was not loaded, and `omim_phenotypes` stays unpublished
  # so a pass naming it reports NOT EVALUATED instead of matching nothing.
  OPTIONAL_SOURCES = [ OmimGenemap::SOURCE ].freeze
  SUMMARY_SOURCES = (DIRECT_SOURCES + OPTIONAL_SOURCES).freeze

  # The files behind those rows, by the names ReferenceKnowledgeLoader records
  # their releases under.
  RELEASE_SOURCES = %w[
    hpo_terms hpo_gene_phenotype hpo_gene_disease hpo_disease_phenotype mondo gencc
    clingen_validity clingen_dosage g2p cgd gnomad_constraint gnomad_lof_curation
    omim_genemap
  ].freeze

  OMIM_FIELDS = %w[omim_phenotypes].freeze
  FIELDS = (%w[
    gene_evidence hpo_ids hpo_terms hpo_disease_phenotypes disease_ids mondo_terms
    gnomad_constraint_pli gnomad_constraint_loeuf gnomad_constraint_mis_z
    gnomad_lof_curation_verdict gnomad_lof_curation_flags
  ] + OMIM_FIELDS).freeze

  # A copy-number or structural call has no `gene_symbol` and gets no gene
  # summary, but it does get the OMIM phenotypes of every gene it spans: that is
  # what TCAG's `OMIM_Morbid` column said about a CNV, and the gene-disease
  # question a reviewer asks first of a deletion. Capped because a large call
  # spans up to 200 genes (`cnv_gene_symbols`).
  SPANNED_GENE_KEYS = %w[cnv_gene_symbols sv_gene_symbols].freeze
  OMIM_PHENOTYPE_LIMIT = 100
  EVIDENCE_BATCH_SIZE = 2_000

  # The summary is a property of the gene, not of the allele, and alleles arrive
  # in position order — a batch of 2,000 covers about 7 distinct genes on the
  # reference trio. Building it per allele meant computing the identical answer
  # 286 times over, and re-querying the same genes on every batch they spanned.
  #
  # Bounded because the cached summaries are not small (3.1 KB each as jsonb, more
  # as a Ruby hash) and the production host has 15 GB. Position order gives strong
  # locality: once the walk leaves a gene it almost never returns, so a few
  # thousand entries captures essentially all of the reuse and plain insertion
  # order is a good enough eviction rule.
  SUMMARY_CACHE_LIMIT = 4_000

  def annotate!
    started = Time.current
    verify_loaded!
    retract_run_fields!(FIELDS)
    annotations = enrichment_scope(
      AlleleAnnotation
        .where(analysis_run_id: run.id, source_key: AlleleAnnotation::NATIVE_SOURCE)
        .joins("JOIN run_variants ON run_variants.allele_id = allele_annotations.allele_id " \
               "AND run_variants.analysis_run_id = allele_annotations.analysis_run_id")
    )
    processed = annotations.count
    matched = 0
    @summaries = {}
    @omim = {}
    @omim_loaded = ReferenceEvidenceRecord.where(source: OmimGenemap::SOURCE).exists?
    lof_verdicts = curated_lof_verdicts
    annotations.find_in_batches(batch_size: EVIDENCE_BATCH_SIZE) do |batch|
      symbol_by_allele = batch.to_h do |annotation|
        payload = annotation.payload
        [
          annotation.allele_id,
          payload["gene_symbol"] || payload["dbnsfp_gene_symbol"] ||
            payload["pext_gene_symbol"] || payload["clinvar_gene_symbol"]
        ]
      end
      symbols = symbol_by_allele.values.compact.flat_map { |value| value.to_s.split(/[;,]/) }
                                .map { |value| value.strip.upcase }.reject(&:empty?).uniq
      spanned_by_allele = @omim_loaded ? spanned_genes(batch) : {}
      cache_omim!(symbols + spanned_by_allele.values.flatten)
      cache_summaries!(symbols)

      patches = {}
      symbol_by_allele.each do |allele_id, raw_symbol|
        merge_patch!(patches, allele_id, lof_verdicts[allele_id]) if lof_verdicts.key?(allele_id)

        symbol = raw_symbol.to_s.split(/[;,]/).first.to_s.strip.upcase
        next if symbol.empty?

        summary = @summaries[symbol]
        next if summary.nil?

        merge_patch!(patches, allele_id, summary)
      end
      spanned_by_allele.each do |allele_id, genes|
        next if symbol_by_allele[allele_id].present?

        entries = genes.flat_map { |gene| @omim[gene] || [] }.first(OMIM_PHENOTYPE_LIMIT)
        merge_patch!(patches, allele_id, "omim_phenotypes" => entries) if entries.any?
      end
      writer.merge!(patches)
      matched += patches.size
      # After the batch has read everything it cached, never during: a batch of
      # large CNVs spans thousands of genes, more than the cache holds.
      evict!
    end

    fields = @omim_loaded ? FIELDS : FIELDS - OMIM_FIELDS
    publish_available_fields!(fields)
    receipt(
      processed: processed, matched: matched, fields: fields, started: started,
      "storage" => "postgresql:reference_evidence_records",
      "sources" => (REQUIRED_SOURCES + OPTIONAL_SOURCES)
                     .index_with { |source| ReferenceEvidenceRecord.where(source: source).count }
                     .merge("mondo_terms" => ReferenceTerm.where(ontology: "MONDO").count,
                            "hpo_terms" => ReferenceTerm.where(ontology: "HP").count),
      "omim" => @omim_loaded ? "loaded" : "not loaded (licensed; rake annotations:fetch_omim, then load_knowledge SOURCES=omim_genemap)",
      # Which release of each file this run read, stamped now rather than looked
      # up when the receipt is shown (X4).
      "releases" => ReferenceDataRelease.stamp(RELEASE_SOURCES)
    )
  end

  private

  # Build and cache summaries for the symbols not already held. Only the unseen
  # ones are queried, so a gene spanning fifty batches is fetched once.
  #
  # nil is cached as deliberately as a summary: a gene with no curated evidence is
  # a fact worth remembering, and re-querying it for every allele in a long
  # uncurated gene is what this exists to avoid.
  def cache_summaries!(symbols)
    wanted = symbols.reject { |symbol| @summaries.key?(symbol) }
    return if wanted.empty?

    records = ReferenceEvidenceRecord.for_genes(wanted).where(source: SUMMARY_SOURCES).order(:source, :id)
                                     .group_by { |record| record.gene_symbol.to_s.upcase }
    disease_ids = records.values.flatten.filter_map(&:disease_id).uniq
    disease_links = ReferenceEvidenceRecord.where(
      source: "hpo_disease_phenotype", disease_id: disease_ids
    ).select(:disease_id, :phenotype_id, :classification).group_by(&:disease_id)
    phenotype_ids = (records.values.flatten.filter_map(&:phenotype_id) +
                     disease_links.values.flatten.filter_map(&:phenotype_id)).uniq
    hpo_terms = term_names("HP", phenotype_ids)
    mondo_terms = mondo_matches(disease_ids)

    wanted.each do |symbol|
      gene_records = records[symbol] || []
      @summaries[symbol] =
        if gene_records.empty?
          nil
        else
          compact_summary(gene_records, disease_links, hpo_terms, mondo_terms)
            .merge({ "omim_phenotypes" => @omim[symbol].presence }.compact)
        end
    end
  end

  # OMIM's phenotypes per gene, cached like the summaries and for the same
  # reason, but on their own: a CNV's spanned genes need these and nothing else.
  # Empty when OMIM is not loaded, so nothing is written.
  def cache_omim!(symbols)
    return unless @omim_loaded

    wanted = symbols.uniq.reject { |symbol| @omim.key?(symbol) }
    return if wanted.empty?

    found = ReferenceEvidenceRecord.for_genes(wanted).where(source: OmimGenemap::SOURCE).order(:id)
                                   .group_by { |record| record.gene_symbol.to_s.upcase }
    wanted.each { |symbol| @omim[symbol] = (found[symbol] || []).map { |record| OmimGenemap.entry(record) } }
  end

  # The genes each copy-number or structural call spans, in the order its source
  # listed them. Only for rows without a `gene_symbol` of their own.
  def spanned_genes(batch)
    batch.each_with_object({}) do |annotation, out|
      genes = SPANNED_GENE_KEYS.flat_map { |key| annotation.payload[key].to_s.split(/[;,]/) }
                               .map { |gene| gene.strip.upcase }.reject(&:empty?).uniq
      out[annotation.allele_id] = genes if genes.any?
    end
  end

  def evict!
    [ @summaries, @omim ].each do |cache|
      excess = cache.size - SUMMARY_CACHE_LIMIT
      cache.keys.first(excess).each { |key| cache.delete(key) } if excess.positive?
    end
  end

  # gnomAD's manual LoF curation is 734 variants for the whole genome, so the whole
  # set is resolved once per run rather than queried per batch: hash each curated
  # variant into the allele key this database already uses, then look the lot up
  # through the unique index in a single query. Runs that contain none of them pay
  # one indexed miss.
  def curated_lof_verdicts
    by_hash = ReferenceEvidenceRecord.where(source: "gnomad_lof_curation").each_with_object({}) do |record, out|
      hash = curated_allele_hash(record.payload["Variant ID"])
      out[hash] = record if hash
    end
    return {} if by_hash.empty?

    Allele.where(allele_hash: by_hash.keys).pluck(:id, :allele_hash).to_h do |allele_id, hash|
      record = by_hash.fetch(hash)
      [ allele_id, {
        "gnomad_lof_curation_verdict" => record.classification.presence,
        "gnomad_lof_curation_flags" => raised_flags(record.payload)
      }.compact ]
    end
  end

  # "1-8355104-CTTCT-C" — gnomAD's own variant id, bare contig and no assembly.
  def curated_allele_hash(variant_id)
    chrom, pos, ref, alt = variant_id.to_s.split("-", 4)
    return nil if alt.blank? || ref.blank? || pos.to_i <= 0

    accession = Grch38Contigs.accession_for(chrom)
    return nil if accession.nil?

    Allele.canonical_hash(
      assembly_accession: Grch38Contigs::ASSEMBLY_ACCESSION,
      chromosome_accession: accession, pos: pos.to_i, ref: ref, alt: alt
    )
  end

  # The 22 "Flag ..." columns are almost all FALSE. Only the raised ones carry
  # information, and they are what explains a verdict to a reviewer.
  def raised_flags(payload)
    payload.filter_map do |key, value|
      key.delete_prefix("Flag ") if key.start_with?("Flag ") && value.to_s.casecmp?("TRUE")
    end.presence
  end

  def verify_loaded!
    loaded = ReferenceEvidenceRecord.distinct.pluck(:source)
    missing = REQUIRED_SOURCES - loaded
    missing << "MONDO terms" unless ReferenceTerm.where(ontology: "MONDO").exists?
    missing << "HPO terms" unless ReferenceTerm.where(ontology: "HP").exists?
    return if missing.empty?
    raise PreflightError,
          "reference knowledge not loaded: #{missing.join(', ')}; run `bundle exec rake annotations:load_knowledge`"
  end

  def compact_summary(records, disease_links, hpo_term_names, mondo_term_names)
    grouped = records.group_by(&:source)
    disease_ids = records.filter_map(&:disease_id).uniq
    related = disease_ids.to_h { |disease_id| [ disease_id, disease_links[disease_id] || [] ] }
    hpo_ids = (records.filter_map(&:phenotype_id) + related.values.flatten.filter_map(&:phenotype_id)).uniq
    constraint = constraint_payload(grouped["gnomad_constraint"])
    {
      "gene_evidence" => grouped.transform_values do |source_records|
        {
          "count" => source_records.size,
          "classifications" => source_records.filter_map(&:classification).uniq,
          "inheritance" => source_records.filter_map(&:inheritance).uniq,
          "disease_ids" => source_records.filter_map(&:disease_id).uniq.first(100),
          "phenotype_ids" => source_records.filter_map(&:phenotype_id).uniq.first(200)
        }
      end,
      "hpo_ids" => hpo_ids.first(500),
      "hpo_terms" => hpo_ids.first(500).filter_map do |term_id|
        name = hpo_term_names[term_id]
        { "id" => term_id, "name" => name }.compact if name
      end,
      "hpo_disease_phenotypes" => related.transform_values do |links|
        {
          "count" => links.size,
          "phenotype_ids" => links.filter_map(&:phenotype_id).uniq.first(500),
          "evidence" => links.filter_map(&:classification).uniq
        }
      end,
      "disease_ids" => disease_ids.first(250),
      "mondo_terms" => disease_ids.first(250).flat_map { |disease_id| mondo_term_names[disease_id] || [] }
                                  .uniq { |term| term["id"] }.first(250),
      "gnomad_constraint_pli" => numeric_payload(constraint, "lof.pLI", "lof_hc_lc.pLI"),
      "gnomad_constraint_loeuf" => numeric_payload(constraint, "lof.oe_ci.upper"),
      "gnomad_constraint_mis_z" => numeric_payload(constraint, "mis.z_score")
    }
  end

  # gnomAD publishes one constraint row per transcript — 21 for SCN2A — and pLI and
  # LOEUF differ between them. Taking whichever row was inserted first picks a
  # non-MANE transcript for 47% of genes, which quietly changes the number PVS1
  # and PP2 read. MANE Select is the clinical reference transcript, so that is the
  # row; canonical is the fallback for the genes MANE does not cover.
  def constraint_payload(records)
    rows = Array(records)
    return {} if rows.empty?

    chosen = rows.find { |record| record.payload["mane_select"].to_s == "true" } ||
             rows.find { |record| record.payload["canonical"].to_s == "true" } ||
             rows.first
    chosen.payload
  end

  def numeric_payload(payload, *keys)
    value = keys.lazy.map { |key| payload[key] }.find(&:present?)
    float(value)
  end

  def term_names(ontology, ids)
    return {} if ids.empty?
    ReferenceTerm.where(ontology: ontology, term_id: ids).pluck(:term_id, :name).to_h
  end

  def mondo_matches(disease_ids)
    matches = Hash.new { |hash, key| hash[key] = [] }
    direct_ids = disease_ids.grep(/\AMONDO:/)
    ReferenceTerm.where(ontology: "MONDO", term_id: direct_ids).find_each do |term|
      matches[term.term_id] << { "id" => term.term_id, "name" => term.name }.compact
    end

    sources_by_xref = Hash.new { |hash, key| hash[key] = [] }
    (disease_ids - direct_ids).each do |disease_id|
      sources_by_xref[mondo_xref(disease_id)] << disease_id
    end
    return matches if sources_by_xref.empty?

    ReferenceTerm.where(ontology: "MONDO")
                 .where("xrefs && ARRAY[?]::varchar[]", sources_by_xref.keys).find_each do |term|
      term.xrefs.each do |xref|
        sources_by_xref.fetch(xref, []).each do |disease_id|
          matches[disease_id] << { "id" => term.term_id, "name" => term.name }.compact
        end
      end
    end
    matches
  end

  def mondo_xref(disease_id)
    disease_id.to_s.sub(/\A(?:ORPHA|ORPHANET):/i, "Orphanet:")
  end
end
