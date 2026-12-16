module ReferenceData
  # These sources have different meanings for "classification". Never fold
  # HPO evidence codes, validity assertions and dosage assessments into a score.
  class Evidence
    def initialize(mappings, genes, releases)
      @mappings, @genes, @releases = mappings, genes, releases
    end

    def association(record)
      common(record).merge(
        disease_id: @mappings.term.term_id, gene_id: @genes.canonical(record.gene_id),
        gene_symbol: record.gene_symbol, classification_original: record.classification,
        inheritance_original: record.inheritance,
        inheritance_id: record.payload["moi_curie"], mapping: @mappings.for_id(record.disease_id)
      )
    end

    def phenotype(record, names)
      p = record.payload
      common(record).merge(
        disease_id: @mappings.term.term_id, hpo_id: record.phenotype_id,
        label: names[record.phenotype_id], frequency_original: p["frequency"].presence,
        onset: p["onset"].presence, sex: p["sex"].presence, modifier: p["modifier"].presence,
        qualifier: p["qualifier"].presence, evidence_code: record.classification,
        mapping: @mappings.for_id(record.disease_id)
      )
    end

    def mechanism(record)
      p = record.payload
      if record.source == "clingen_dosage"
        common(record).merge(
          scope: "gene", disease_id: nil, context_for_disease_id: @mappings.term.term_id,
          gene_id: @genes.canonical(record.gene_id),
          haploinsufficiency: p["HAPLOINSUFFICIENCY"], triplosensitivity: p["TRIPLOSENSITIVITY"]
        )
      else
        association(record).merge(
          scope: "disease_gene", molecular_mechanism: p["molecular mechanism"].presence,
          mechanism_support: p["molecular mechanism support"].presence,
          allelic_requirement: p["allelic requirement"].presence,
          variant_consequence: p["variant consequence"].presence
        )
      end
    end

    private

    def common(record)
      { id: "#{record.source}:#{record.record_key}", provenance: provenance(record) }
    end

    def provenance(record)
      p = record.payload
      release = @releases[record.source]
      {
        source: record.source, source_record_key: record.record_key,
        source_version: release&.version, source_sha256: release&.sha256,
        imported_at: release&.imported_at,
        reviewed_at: p["CLASSIFICATION DATE"] || p["date of last review"] || p["submitted_as_date"] || p["DATE"],
        biocuration: p["biocuration"],
        submitter: p["submitter_title"] || p["GCEP"],
        upstream_assertion_id: p["submitted_as_submission_id"] || p["g2p id"],
        report_url: safe_url(p["ONLINE REPORT"] || p["submitted_as_public_report_url"]),
        references: references(record)
      }
    end

    def references(record)
      p = record.payload
      raw = case record.source
      when "gencc" then p["submitted_as_pmids"]
      when "g2p" then p["publications"]
      when "hpo_disease_phenotype" then p["reference"]
      end
      raw.to_s.split(/[;,\s]+/).filter_map do |value|
        case value
        when /\A(?:PMID:)?(\d+)\z/
          { type: "PMID", id: Regexp.last_match(1), url: "https://pubmed.ncbi.nlm.nih.gov/#{Regexp.last_match(1)}/" }
        when /\A(?:PMCID:)?(PMC\d+)\z/
          { type: "PMCID", id: Regexp.last_match(1), url: "https://pmc.ncbi.nlm.nih.gov/articles/#{Regexp.last_match(1)}/" }
        else
          # Preserve source identifiers we cannot safely normalize (e.g. OMIM).
          { type: "source_reference", id: value, url: safe_url(value) } if value.present?
        end
      end.uniq
    end

    def safe_url(value)
      uri = URI.parse(value.to_s)
      value if %w[http https].include?(uri.scheme) && uri.host.present?
    rescue URI::InvalidURIError
      nil
    end
  end
end
