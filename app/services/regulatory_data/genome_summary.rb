module RegulatoryData
  # The whole network at genome scale, for the regulation map's overview:
  # every link counted rather than a page of them (docs/ARCHITECTURE.md,
  # "Regulatory network explorer").
  #
  # - bins: links leaving (regulators) and arriving (targets) per stretch of
  #   each chromosome, BIN_COUNT stretches across the genome at a round size;
  # - pairs: links from one chromosome to another (or within one), with how
  #   many are curated, activating and repressing (signed is the two
  #   together), and where on each they sit on average;
  # - hubs: the regulators with the most targets.
  #
  # Filters as the explorer has them (tiers, effect, source, publications).
  # Each pass reads every link, so the result is cached per genome and
  # filters until an import touches the genome.
  class GenomeSummary
    BIN_COUNT = 400
    BIN_SIZES = [ 10_000, 20_000, 50_000, 100_000, 200_000, 500_000, 1_000_000, 2_000_000, 5_000_000, 10_000_000 ].freeze
    HUBS = 12
    CURATED = %w[high medium].freeze

    def initialize(genome, params)
      @genome = genome
      @confidence = csv(params[:confidence], %w[high medium low inferred], GeneInteraction.confidences.keys)
      @types = csv(params[:interaction_type], %w[activates represses binds], %w[activates represses binds])
      @sources = csv(params[:source_db], GeneInteraction::SOURCE_DBS, GeneInteraction::SOURCE_DBS)
      @publications = publications(params[:min_publications])
    end

    def call
      key = [ "regulation-summary/v2", @genome.id, @genome.updated_at&.to_f, @confidence, @types, @sources, @publications ]
      Rails.cache.fetch(key, expires_in: 12.hours) { compute }
    end

    private

    def compute
      bin = bin_size
      rows = scope.joins("INNER JOIN genes src ON src.id = gene_interactions.source_gene_id " \
                         "INNER JOIN genes tgt ON tgt.id = gene_interactions.target_gene_id")
                  .group("src.chromosome_accession", "src.start / #{bin}", "tgt.chromosome_accession", "tgt.start / #{bin}")
                  .pluck("src.chromosome_accession", Arel.sql("src.start / #{bin}"), "tgt.chromosome_accession", Arel.sql("tgt.start / #{bin}"),
                         Arel.sql("count(*)"), Arel.sql("count(*) FILTER (WHERE gene_interactions.confidence IN ('high', 'medium'))"),
                         Arel.sql("count(*) FILTER (WHERE #{Explorer::EFFECT_SQL} = 'activates')"),
                         Arel.sql("count(*) FILTER (WHERE #{Explorer::EFFECT_SQL} = 'represses')"),
                         Arel.sql("sum(src.start)"), Arel.sql("sum(tgt.start)"))
      out = Hash.new(0)
      into = Hash.new(0)
      pairs = Hash.new { |h, k| h[k] = { links: 0, curated: 0, activates: 0, represses: 0, source_sum: 0, target_sum: 0 } }
      rows.each do |src_chr, src_bin, tgt_chr, tgt_bin, links, curated, activates, represses, src_sum, tgt_sum|
        out[[ src_chr, src_bin ]] += links
        into[[ tgt_chr, tgt_bin ]] += links
        pair = pairs[[ src_chr, tgt_chr ]]
        pair[:links] += links
        pair[:curated] += curated
        pair[:activates] += activates
        pair[:represses] += represses
        pair[:source_sum] += src_sum.to_i
        pair[:target_sum] += tgt_sum.to_i
      end
      {
        genome_accession: @genome.accession_number,
        bin_size: bin,
        total: rows.sum { |r| r[4] },
        bins: (out.keys | into.keys).sort.map do |chr, index|
          { chromosome: chr, start: index * bin + 1, stop: (index + 1) * bin, regulators: out[[ chr, index ]], targets: into[[ chr, index ]] }
        end,
        pairs: pairs.map do |(src, tgt), p|
          { source: src, target: tgt, links: p[:links], curated: p[:curated], activates: p[:activates], represses: p[:represses],
            signed: p[:activates] + p[:represses],
            source_position: p[:source_sum] / p[:links], target_position: p[:target_sum] / p[:links] }
        end.sort_by { |p| -p[:links] },
        hubs: hubs
      }
    end

    # Links that pass the filters, between loci on the map's chromosomes.
    def scope
      contigs = @genome.chromosomes.where(role: [ nil, "assembled-molecule" ])
      mapped = Gene.where(chromosome_accession: contigs.select(:chr_accession)).where("genes.start > 0 AND genes.stop >= genes.start")
      GeneInteraction.where(genome_id: @genome.id, confidence: @confidence, source_db: @sources)
                     .where(source_gene_id: mapped.select(:id), target_gene_id: mapped.select(:id))
                     .where("#{Explorer::EFFECT_SQL} IN (?)", @types)
                     .where("COALESCE(cardinality(gene_interactions.pubmed_ids), 0) >= ?", @publications)
    end

    def hubs
      counts = scope.group(:source_gene_id).order(Arel.sql("count(*) DESC")).limit(HUBS).count
      genes = Gene.where(id: counts.keys).pluck(:id, :gene_id, :symbol, :chromosome_accession, :start, :stop).index_by(&:first)
      counts.filter_map do |id, targets|
        row = genes[id] or next
        { gene: { id: row[0], ncbi_id: row[1], symbol: row[2], chromosome: row[3], start: row[4], stop: row[5] }, targets: targets }
      end
    end

    # A round size that cuts the genome into about BIN_COUNT stretches.
    def bin_size
      length = @genome.chromosomes.where(role: [ nil, "assembled-molecule" ]).sum(:sequence_length).nonzero? || @genome.sequence_length.to_i
      BIN_SIZES.find { |size| length / size <= BIN_COUNT } || BIN_SIZES.last
    end

    def publications(value)
      return 0 if value.blank?

      Integer(value.to_s, 10).clamp(0, 1000)
    rescue ArgumentError
      raise ArgumentError, "Invalid min_publications"
    end

    def csv(value, default, allowed)
      values = value.present? ? value.to_s.split(",").map(&:strip) : default
      raise ArgumentError, "Invalid filter value" unless (values - allowed).empty?
      values
    end
  end
end
