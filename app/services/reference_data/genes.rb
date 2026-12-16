module ReferenceData
  class Genes
    # Deliberately excludes sequences and free-form JSON annotation payloads.
    COLUMNS = %i[id gene_id symbol xrefs genome_id chromosome_accession start stop orientation
                 transcript_accession uniprot_accession updated_at].freeze
    TRANSCRIPT_COLUMNS = %i[id gene_id ncbi_gene_id chromosome_accession transcript_accession updated_at].freeze

    attr_reader :items, :warnings

    def initialize(genome, identities)
      @genome = genome
      @warnings = []
      inputs = identities.map { |id, symbol| [ self.class.normalize(id), symbol ] }.uniq
        .sort_by { |id, symbol| [ id.to_s, symbol.to_s ] }
      @rows = find_rows(inputs.filter_map(&:first))
      @transcripts = find_transcripts
      @canonical = {}
      @rows.group_by(&:gene_id).each do |ncbi, rows|
        next unless ncbi
        hgnc = rows.filter_map { |row| self.class.normalize(row.xrefs&.dig("HGNC")) }.grep(/\AHGNC:/).uniq
        if hgnc.size == 1
          @canonical["NCBIGene:#{ncbi}"] = hgnc.first
        elsif hgnc.size > 1
          warnings << { code: "ambiguous_gene_identity", gene_id: "NCBIGene:#{ncbi}" }
        end
      end
      @items = inputs.reject { |id, _| id.nil? }.group_by { |id, _| canonical(id) }
        .sort_by(&:first).map { |id, values| serialize(id, values) }
      warnings << { code: "gene_identity_unavailable", count: inputs.count { |id, _| id.nil? } } if inputs.any? { |id, _| id.nil? }
    end

    def self.normalize(value)
      id = value.to_s.strip
      return "NCBIGene:#{id.to_i}" if id.match?(/\A\d+\z/)
      return "NCBIGene:#{id.split(':').last.to_i}" if id.match?(/\ANCBIGene:\d+\z/)
      return id if id.match?(/\AHGNC:\d+\z/)
      nil
    end

    def canonical(id)
      normalized = self.class.normalize(id)
      @canonical.fetch(normalized, normalized)
    end

    def fingerprint
      [ @rows.map(&:attributes), @transcripts.map(&:attributes) ]
    end

    private

    def find_rows(ids)
      hgnc = ids.grep(/\AHGNC:/)
      ncbi = ids.grep(/\ANCBIGene:/).map { |id| id.split(":").last.to_i }
      base = @genome.genes
      base.where("xrefs ->> 'HGNC' IN (?)", hgnc)
        .or(base.where(gene_id: ncbi)).select(*COLUMNS).order(:id).to_a
    end

    def find_transcripts
      base = @genome.transcripts.representative
      base.where(gene_id: @rows.map(&:id)).or(base.where(ncbi_gene_id: @rows.filter_map(&:gene_id).map(&:to_s)))
        .select(*TRANSCRIPT_COLUMNS).order(:id).to_a
    end

    def serialize(id, inputs)
      rows = @rows.select do |row|
        canonical("NCBIGene:#{row.gene_id}") == id || self.class.normalize(row.xrefs&.dig("HGNC")) == id
      end
      loci = rows.filter_map { |row| locus(row) }.uniq { |l| [ l[:chromosome_accession], l[:start], l[:stop] ] }
      warnings << { code: "location_unavailable", gene_id: id } if loci.empty?
      {
        id: id, symbol: rows.filter_map(&:symbol).first || inputs.filter_map(&:last).first,
        hgnc_id: id.start_with?("HGNC:") ? id : nil,
        ncbi_gene_ids: (rows.filter_map(&:gene_id).map(&:to_s) + inputs.map(&:first).grep(/\ANCBIGene:/).map { |x| x.split(":").last }).uniq,
        ensembl_gene_ids: rows.flat_map { |row| Array(row.xrefs&.dig("Ensembl")) }.uniq,
        uniprot_accessions: rows.filter_map { |row| row.uniprot_accession.presence }.uniq,
        loci: loci
      }
    end

    def locus(row)
      return unless row.chromosome_accession.present? && row.start.to_i.positive? && row.stop.to_i >= row.start.to_i
      transcript = @transcripts.find do |tx|
        tx.chromosome_accession == row.chromosome_accession &&
          (tx.gene_id == row.id || (row.gene_id && tx.ncbi_gene_id == row.gene_id.to_s))
      end
      path = "/api/genomes/#{@genome.accession_number}"
      params = { contig: row.chromosome_accession, start: row.start, stop: row.stop, all_isoforms: 1 }
      links = { transcript_structures: "#{path}/gene_structures?#{params.to_query}" }
      if row.gene_id
        links[:regulatory_interactions] = "#{path}/regulatory_interactions?#{ { gene: row.gene_id, direction: 'both', confidence: 'high,medium,low', limit: 50, offset: 0 }.to_query}"
        if transcript&.transcript_accession.present?
          links[:gene_sequence] = "#{path}/gene_sequence?#{ { geneID: row.gene_id, contig: row.chromosome_accession, transcript: transcript.transcript_accession }.to_query}"
        end
      end
      { assembly_accession: @genome.accession_number, chromosome_accession: row.chromosome_accession,
        start: row.start, stop: row.stop, coordinate_system: "1-based-inclusive",
        strand: { "plus" => "+", "minus" => "-", "+" => "+", "-" => "-" }[row.orientation],
        representative_transcript: transcript&.transcript_accession, links: links }
    end
  end
end
