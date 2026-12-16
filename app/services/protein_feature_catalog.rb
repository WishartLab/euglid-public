# Fetches and parses UniProt's positional features for the reviewed human
# proteome (E5). The rake task is a thin wrapper over this.
#
# A service rather than logic in the task, because the parsing is the part with
# teeth — UniProt joins features with "; " and joins a feature's own attributes
# with "; " too, so a naive split shreds `/note="Helical; Name=S5 of repeat II"`
# into two half-features with invented spans. That deserves tests, and a rake task
# is not a testable unit.
class ProteinFeatureCatalog
  RELEASE_SOURCE = "uniprot_features".freeze

  STREAM_URL = "https://rest.uniprot.org/uniprotkb/stream" \
               "?query=reviewed:true+AND+organism_id:9606" \
               "&fields=accession,gene_primary,length,ft_domain,ft_transmem," \
               "ft_act_site,ft_binding,ft_motif&format=tsv&compressed=true".freeze

  # Column order is fixed by the `fields=` list in the URL, not discovered from the
  # header — UniProt's header labels are prose ("Transmembrane") and have changed
  # before, while the field ids in the query have not.
  COLUMN_INDEX = { "accession" => 0, "gene" => 1, "length" => 2, "DOMAIN" => 3,
                   "TRANSMEM" => 4, "ACT_SITE" => 5, "BINDING" => 6, "MOTIF" => 7 }.freeze

  # The real boundary between two features is a "; " that precedes a feature
  # keyword. Anything else is inside one.
  FEATURE_SPLIT = /;\s*(?=(?:DOMAIN|TRANSMEM|ACT_SITE|BINDING|MOTIF)\s)/
  FEATURE_SPAN  = /\A(DOMAIN|TRANSMEM|ACT_SITE|BINDING|MOTIF)\s+(\d+)(?:\.\.(\d+))?/
  FEATURE_NOTE  = /\/note="([^"]*)"/
  # UniProt writes a transmembrane note as `Helical; Name=S5 of repeat II`, where
  # the topology is the same word on almost every one and the name is the part a
  # reader needs.
  FEATURE_NAMED = /\bName=(.+)\z/

  Result = Data.define(:features, :proteins, :by_type)

  class << self
    # `release` is UniProt's own (the X-UniProt-Release header of the fetch, or
    # what the operator states for a FILE= load), recorded with the rows (X4).
    def load!(lines, release: nil)
      lines = Array(lines)
      rows, proteins = build_rows(lines)

      # Replace rather than merge. A UniProt release that *removes* a feature has
      # said something, and an upsert would keep asserting the old span for ever.
      ProteinFeature.transaction do
        ProteinFeature.delete_all
        rows.each_slice(5_000) do |slice|
          ProteinFeature.insert_all(slice, unique_by: "index_protein_features_unique_span")
        end
        ReferenceDataRelease.record!(source: RELEASE_SOURCE, version: release, record_count: rows.size,
                                     sha256: Digest::SHA256.hexdigest(lines.join))
      end

      Result.new(features: ProteinFeature.count, proteins: proteins,
                 by_type: ProteinFeature.group(:feature_type).count.sort.to_h)
    end

    Fetched = Data.define(:lines, :release)

    def fetch_stream = fetch.lines

    # The lines and the release UniProt served them from. UniProt's REST API names
    # its release in a response header and nowhere in the TSV, so it has to be
    # kept at fetch time or not at all.
    def fetch
      require "net/http"
      require "zlib"
      require "stringio"

      response = Net::HTTP.get_response(URI(STREAM_URL))
      unless response.is_a?(Net::HTTPSuccess)
        raise "UniProt returned HTTP #{response.code}"
      end
      release = [ response["X-UniProt-Release"], response["X-UniProt-Release-Date"] ].compact

      body = response.body
      # `compressed=true` gzips the payload, and Net::HTTP transparently un-gzips a
      # Content-Encoding — so the body may already be plain. Decompressing on the
      # gzip magic rather than on a header is what avoids the double-gzipped file
      # this produced the first time it was fetched by hand.
      body = Zlib::GzipReader.new(StringIO.new(body)).read if body[0, 2] == "\x1f\x8b".b
      Fetched.new(lines: body.lines,
                  release: release.any? ? "UniProt #{release.join(', ')}" : nil)
    end

    # "DOMAIN 1905..1934; /note=\"IQ\"; /evidence=…" -> [{start_pos:, end_pos:, name:}]
    def parse_features(cell)
      return [] if cell.to_s.strip.empty?

      cell.split(FEATURE_SPLIT).filter_map do |chunk|
        match = FEATURE_SPAN.match(chunk.strip)
        # An uncertain boundary ("<1..50", "?..90") does not match, and is dropped
        # rather than guessed at: a criterion should not rest on a span UniProt
        # itself declines to state.
        next if match.nil?

        note = FEATURE_NOTE.match(chunk)&.captures&.first.to_s.strip
        start_pos = Integer(match[2])
        { start_pos: start_pos, end_pos: (match[3] ? Integer(match[3]) : start_pos),
          name: (FEATURE_NAMED.match(note)&.captures&.first || note).presence }
      end
    end

    private

    def build_rows(lines)
      rows = []
      proteins = 0
      now = Time.current

      lines.drop(1).each do |line|
        cols = line.chomp.split("\t", -1)
        next if cols.size <= COLUMN_INDEX["MOTIF"]

        symbol = cols[COLUMN_INDEX["gene"]].to_s.strip.upcase
        next if symbol.empty?

        proteins += 1
        accession = cols[COLUMN_INDEX["accession"]].to_s.strip
        length = Integer(cols[COLUMN_INDEX["length"]], exception: false)
        ProteinFeature::TYPES.each do |type|
          parse_features(cols[COLUMN_INDEX[type]]).each do |feature|
            rows << feature.merge(gene_symbol: symbol, uniprot_accession: accession,
                                  feature_type: type, protein_length: length,
                                  created_at: now, updated_at: now)
          end
        end
      end
      [ rows, proteins ]
    end
  end
end
