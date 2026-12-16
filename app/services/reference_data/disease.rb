require "digest"

module ReferenceData
  class Disease
    COLLECTIONS = %w[genes gene_associations phenotypes mechanisms].freeze
    ASSOCIATION_SOURCES = %w[gencc clingen_validity g2p hpo_gene_disease].freeze
    SOURCES = (ASSOCIATION_SOURCES + %w[hpo_disease_phenotype clingen_dosage]).freeze
    DEFAULT_ASSEMBLY = "GCF_000001405.40".freeze
    BASE_PATH = "/api/reference/v1/diseases".freeze
    CURSOR_PURPOSE = "reference-disease-v1".freeze

    class Error < StandardError
      attr_reader :code, :status

      def initialize(code, message, status = :bad_request)
        @code, @status = code, status
        super(message)
      end
    end

    def initialize(id, params = {}, collection: nil)
      @id, @params, @collection = id.to_s, params.to_h.stringify_keys, collection
    end

    def call
      validate!
      # The fingerprint and all returned collections must see the same database
      # state during an import. Tests can already own an outer transaction.
      if ActiveRecord::Base.connection.transaction_open?
        build
      else
        ActiveRecord::Base.transaction(isolation: :repeatable_read) { build }
      end
    end

    private

    def validate!
      fail_with("invalid_request", "A MONDO identifier with seven digits is required") unless @id.match?(/\AMONDO:\d{7}\z/)
      if @collection
        fail_with("invalid_request", "Unknown collection") unless COLLECTIONS.include?(@collection)
        token = @params["cursor"]
        fail_with("invalid_request", "A continuation cursor is required") unless token.is_a?(String) && token.bytesize <= 8192
        @cursor = verifier.verified(token, purpose: CURSOR_PURPOSE)
        unless @cursor.is_a?(Hash) && @cursor["disease"] == @id && @cursor["collection"] == @collection
          fail_with("invalid_request", "Invalid or expired continuation cursor")
        end
        @assembly = @cursor.fetch("assembly")
        @page_size = @cursor.fetch("page_size")
        @offset = @cursor.fetch("offset")
        @includes = [ @collection ]
      else
        fail_with("invalid_request", "cursor is only accepted on a collection URL") if @params.key?("cursor")
        @assembly = @params.fetch("assembly", DEFAULT_ASSEMBLY)
        @page_size = integer(@params.fetch("page_size", "100"))
        value = @params.fetch("include", "genes,gene_associations")
        fail_with("invalid_request", "include must be a comma-separated list") unless value.is_a?(String)
        @includes = value.split(",", -1).map(&:strip).uniq
        fail_with("invalid_request", "Unknown or empty include collection") if @includes.empty? || (@includes - COLLECTIONS).any?
        @offset = 0
      end
      fail_with("assembly_unavailable", "Only GRCh38.p14 (#{DEFAULT_ASSEMBLY}) is supported", :unprocessable_entity) unless @assembly == DEFAULT_ASSEMBLY
    end

    def integer(value)
      fail_with("invalid_request", "page_size must be between 1 and 500") unless value.to_s.match?(/\A\d{1,3}\z/)
      number = value.to_i
      fail_with("invalid_request", "page_size must be between 1 and 500") unless number.between?(1, 500)
      number
    end

    def build
      fail_with("reference_data_unavailable", "MONDO is not loaded", :service_unavailable) unless ReferenceTerm.where(ontology: "MONDO").exists?
      @term = ReferenceTerm.find_by(ontology: "MONDO", term_id: @id)
      fail_with("disease_not_found", "MONDO identifier not found", :not_found) unless @term
      @genome = Genome.find_by(accession_number: @assembly, status: "complete")
      fail_with("assembly_unavailable", "The requested reference assembly is not ready", :unprocessable_entity) unless @genome

      @mappings = Mappings.new(@term)
      @releases = ReferenceDataRelease.where(source: SOURCES + %w[mondo hpo_terms]).index_by(&:source)
      @loaded = SOURCES.to_h { |source| [ source, @releases.key?(source) || ReferenceEvidenceRecord.where(source: source).exists? ] }
      @associations = ReferenceEvidenceRecord.where(source: ASSOCIATION_SOURCES, disease_id: @mappings.ids)
      @phenotypes = ReferenceEvidenceRecord.where(source: "hpo_disease_phenotype", disease_id: @mappings.ids)
      @genes = Genes.new(@genome, @associations.distinct.pluck(:gene_id, :gene_symbol))
      dosage = ReferenceEvidenceRecord.where(source: "clingen_dosage", gene_id: @genes.items.map { |gene| gene[:id] })
      @mechanisms = @associations.where(source: "g2p").or(dosage)
      @hpo = ReferenceTerm.where(ontology: "HP", term_id: @phenotypes.select(:phenotype_id)).order(:term_id).to_a
      @hpo_names = @hpo.to_h { |term| [ term.term_id, term.name ] }
      @unlabeled_phenotypes = @phenotypes.distinct.pluck(:phenotype_id).compact - @hpo_names.keys
      @hpo_loaded = @releases.key?("hpo_terms") || ReferenceTerm.where(ontology: "HP").exists?
      @evidence = Evidence.new(@mappings, @genes, @releases)
      @snapshot = fingerprint
      if @cursor && @cursor["snapshot"] != @snapshot
        fail_with("snapshot_expired", "Reference data changed; restart from the disease URL", :conflict)
      end
      @warnings = @genes.warnings.dup
      if @includes.include?("phenotypes") && @unlabeled_phenotypes.any?
        @warnings << { code: "phenotype_label_unavailable", hpo_ids: @unlabeled_phenotypes }
      end
      @warnings << { code: "obsolete_identifier", replaced_by: Array(@term.payload["replaced_by"]) } if obsolete?
      if @mappings.excluded.any?
        @warnings << { code: "excluded_disease_mappings", mappings: @mappings.excluded }
      end
      availability = COLLECTIONS.to_h { |name| [ name, availability(name) ] }
      result = {
        schema_version: "1.0", snapshot_id: @snapshot, requested_mondo_id: @id,
        disease: disease_json, assembly: { accession: @assembly, name: "GRCh38.p14", coordinate_system: "1-based-inclusive" },
        availability: availability, partial: availability.values.any? { |state| state[:complete] == false },
        source_versions: source_versions, warnings: @warnings
      }
      @includes.each { |name| result[name] = page(name) }
      result
    end

    def fingerprint
      # Scoped to this disease. Hash records in SQL to detect even updates that
      # intentionally bypass updated_at; never scan the ClinVar sidecar tables.
      rows = [ @associations, @phenotypes, @mechanisms ].map do |scope|
        scope.order(:source, :record_key).pluck(:source, :record_key, Arel.sql("md5(to_jsonb(reference_evidence_records)::text)"))
      end
      Digest::SHA256.hexdigest([
        "reference-disease-v1", @assembly, @genome.updated_at, @mappings.fingerprint, rows,
        @genes.fingerprint, @hpo.map(&:attributes), @hpo_loaded, @loaded,
        @releases.sort.map { |name, release| [ name, release.attributes ] }
      ].to_json)
    end

    def disease_json
      { id: @term.term_id, name: @term.name, definition: @term.definition, synonyms: @term.synonyms,
        is_obsolete: obsolete?, replaced_by: Array(@term.payload["replaced_by"]), xrefs: @term.xrefs,
        subsets: Array(@term.payload["subset"]), mapping_exclusions: @mappings.excluded }
    end

    def obsolete?
      @term.payload["is_obsolete"] == "true"
    end

    def source_versions
      (%w[mondo hpo_terms] + SOURCES).map do |source|
        release = @releases[source]
        { source: source, version: release&.version, sha256: release&.sha256,
          imported_at: release&.imported_at, record_count: release&.record_count,
          metadata_status: release ? "recorded" : "unknown" }
      end
    end

    def availability(name)
      return { state: "not_requested" } unless @includes.include?(name)
      sources = case name
      when "genes", "gene_associations" then ASSOCIATION_SOURCES
      when "phenotypes" then %w[hpo_disease_phenotype]
      when "mechanisms" then %w[g2p clingen_dosage]
      end
      missing = sources.reject { |source| @loaded[source] }
      missing << "hpo_terms" if name == "phenotypes" && !@hpo_loaded
      # Dosage context depends on the disease's gene identity set, even when a
      # dosage catalogue itself is present.
      missing |= ASSOCIATION_SOURCES.reject { |source| @loaded[source] } if name == "mechanisms"
      count = count_for(name)
      identity_gap = %w[genes gene_associations mechanisms].include?(name) && @genes.warnings.any? { |warning| warning[:code] != "location_unavailable" }
      label_gap = name == "phenotypes" && @unlabeled_phenotypes.any?
      { state: missing.any? && count.zero? ? "unavailable" : (count.zero? ? "empty" : "available"),
        complete: missing.empty? && @mappings.excluded.empty? && !identity_gap && !label_gap, sources_evaluated: sources - missing,
        missing_sources: missing, excluded_mapping_count: @mappings.excluded.size }
    end

    def scope_for(name)
      { "gene_associations" => @associations, "phenotypes" => @phenotypes, "mechanisms" => @mechanisms }.fetch(name)
    end

    def count_for(name)
      @counts ||= {}
      @counts[name] ||= name == "genes" ? @genes.items.size : scope_for(name).count
    end

    def page(name)
      total = count_for(name)
      items = if name == "genes"
        @genes.items.slice(@offset, @page_size) || []
      else
        scope_for(name).order(:source, :record_key).offset(@offset).limit(@page_size).map do |record|
          case name
          when "gene_associations" then @evidence.association(record)
          when "phenotypes" then @evidence.phenotype(record, @hpo_names)
          when "mechanisms" then @evidence.mechanism(record)
          end
        end
      end
      continuation = if @offset + items.size < total
        token = verifier.generate({ "disease" => @id, "collection" => name, "assembly" => @assembly,
          "page_size" => @page_size, "offset" => @offset + items.size, "snapshot" => @snapshot },
          purpose: CURSOR_PURPOSE, expires_in: 24.hours)
        "#{BASE_PATH}/#{@id}/#{name}?#{ { cursor: token }.to_query}"
      end
      { items: items, total: availability(name)[:state] == "unavailable" ? nil : total, returned: items.size, next: continuation }
    end

    def verifier
      Rails.application.message_verifier(CURSOR_PURPOSE)
    end

    def fail_with(code, message, status = :bad_request)
      raise Error.new(code, message, status)
    end
  end
end
