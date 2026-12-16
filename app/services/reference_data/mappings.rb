module ReferenceData
  # xrefs are candidate lookups, never proof of equivalence. Existing ontology
  # imports retained skos:*Match property values even before raw xref qualifiers
  # were retained. Only explicit, unambiguous exact matches may carry evidence.
  class Mappings
    PREFIXES = %w[OMIM Orphanet DECIPHER].freeze

    attr_reader :term, :excluded

    def initialize(term)
      @term = term
      @excluded = []
      @accepted = { term.term_id => "direct_mondo_id" }
      return if term.payload["is_obsolete"] == "true"

      candidates = (term.xrefs + self.class.exact_ids(term)).map { |id| self.class.normalize(id) }
        .uniq.select { |id| PREFIXES.include?(id.split(":").first) }
      exact = self.class.exact_ids(term)
      lookup_ids = candidates.flat_map { |id| self.class.aliases(id) }
      peers = ReferenceTerm.where(ontology: "MONDO")
        .where("xrefs && ARRAY[:ids]::varchar[] OR (payload -> 'property_value') ?| ARRAY[:properties]::text[]",
          ids: lookup_ids.presence || [ "" ],
          properties: lookup_ids.map { |id| "skos:exactMatch #{id}" }.presence || [ "" ]).to_a
      @peer_fingerprint = peers.map { |peer| [ peer.term_id, peer.payload, peer.xrefs ] }.sort_by(&:first)
      candidates.each do |id|
        reason = if !exact.include?(id)
          "not_an_explicit_exact_match"
        elsif peers.any? { |peer| peer.term_id != term.term_id && peer.payload["is_obsolete"] != "true" && self.class.exact_ids(peer).include?(id) }
          "ambiguous_exact_match"
        end
        if reason
          excluded << { original_disease_id: id, reason: reason }
        else
          @accepted[id] = "exact"
        end
      end
    end

    def self.normalize(id)
      id.to_s.sub(/\A(?:ORPHA|ORPHANET):/i, "Orphanet:")
    end

    def self.aliases(id)
      id.start_with?("Orphanet:") ? [ id, id.sub("Orphanet:", "ORPHA:"), id.sub("Orphanet:", "ORPHANET:") ] : [ id ]
    end

    def self.exact_ids(term)
      properties = Array(term.payload["property_value"]).filter_map do |value|
        value.match(/\Askos:exactMatch\s+([^\s]+)(?:\s|\z)/)&.[](1)
      end
      assertions = Array(term.payload["xref_assertions"]).filter_map do |value|
        value.split(/\s+/, 2).first if value.match?(/(?:\{|,)\s*source="MONDO:equivalentTo"\s*(?:,|\})/)
      end
      non_exact = Array(term.payload["property_value"]).filter_map do |value|
        value.match(/\Askos:(?:close|broad|narrow|related)Match\s+([^\s]+)(?:\s|\z)/)&.[](1)
      end
      (properties + assertions).map { |id| normalize(id) }.uniq - non_exact.map { |id| normalize(id) }
    end

    def ids
      @accepted.keys.flat_map { |id| self.class.aliases(id) }
    end

    def for_id(id)
      { original_disease_id: id, mondo_id: term.term_id,
        method: @accepted.fetch(self.class.normalize(id)), source: "MONDO" }
    end

    def fingerprint
      [ term.attributes, @peer_fingerprint, @accepted ]
    end
  end
end
