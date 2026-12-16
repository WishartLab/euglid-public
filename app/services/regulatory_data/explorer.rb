module RegulatoryData
  # Network evidence is anchored at gene loci, not at TF binding sites.
  class Explorer
    # Old imports use "binds" for unknown effects. TFLink detection methods do
    # not encode a sign. Preserve conflicting TRRUST modes as unspecified too.
    EFFECT_SQL = <<~SQL.squish.freeze
      CASE
        WHEN gene_interactions.source_db IN ('tflink', 'tflink_ls') THEN 'binds'
        WHEN gene_interactions.evidence LIKE '%mode=Activation%'
         AND gene_interactions.evidence LIKE '%mode=Repression%' THEN 'binds'
        ELSE gene_interactions.interaction_type
      END
    SQL

    def initialize(genome, params)
      @genome = genome
      @params = params
    end

    def call
      confidence = csv(:confidence, %w[high], GeneInteraction.confidences.keys)
      types = csv(:interaction_type, %w[activates represses binds], %w[activates represses binds])
      sources = csv(:source_db, GeneInteraction::SOURCE_DBS, GeneInteraction::SOURCE_DBS)
      limit = integer(:limit, 50, 1, 500)
      offset = integer(:offset, 0, 0, 1_000_000)
      publications = integer(:min_publications, 0, 0, 1000)
      direction = @params[:direction].presence || "both"
      raise ArgumentError, "Invalid direction" unless %w[both outgoing incoming].include?(direction)
      gene = @params[:gene].to_s.strip.first(100)
      chromosome = @params[:chromosome].to_s

      all = GeneInteraction.where(genome_id: @genome.id)
      # Match only loci on the assembled chromosomes present in the map. Filters,
      # the count and the ordering run on gene_interactions alone, against these
      # gene ids; genes are joined only for the page's rows. A fly-size network
      # (~250,000 links) joined to genes for every count and sort took seconds.
      contigs = @genome.chromosomes.where(role: [ nil, "assembled-molecule" ])
      mapped_genes = Gene.where(chromosome_accession: contigs.select(:chr_accession))
                         .where("genes.start > 0 AND genes.stop >= genes.start")
      mapped = all.where(source_gene_id: mapped_genes.select(:id), target_gene_id: mapped_genes.select(:id))
      scope = mapped.where(confidence: confidence, source_db: sources)
                    .where("#{EFFECT_SQL} IN (?)", types)
                    .where("COALESCE(cardinality(gene_interactions.pubmed_ids), 0) >= ?", publications)
      if gene.present?
        named = mapped_genes.where("LOWER(genes.symbol) = :symbol OR CAST(genes.gene_id AS text) = :id",
                                   symbol: gene.downcase, id: gene).select(:id)
        scope = case direction
        when "outgoing" then scope.where(source_gene_id: named)
        when "incoming" then scope.where(target_gene_id: named)
        else either_endpoint(scope, named)
        end
        # One pair's records: the gene and this partner (genes.id), either way.
        if (partner = @params[:partner].presence)
          partner = Integer(partner.to_s, 10)
          table = GeneInteraction.arel_table
          scope = scope.where(table[:source_gene_id].in(named.arel).and(table[:target_gene_id].eq(partner))
                                .or(table[:target_gene_id].in(named.arel).and(table[:source_gene_id].eq(partner))))
        end
      end
      scope = either_endpoint(scope, mapped_genes.where(chromosome_accession: chromosome).select(:id)) if chromosome.present?
      # One ribbon of the overview: links from one chromosome to another.
      if @params[:source_chromosome].present?
        scope = scope.where(source_gene_id: mapped_genes.where(chromosome_accession: @params[:source_chromosome].to_s).select(:id))
      end
      if @params[:target_chromosome].present?
        scope = scope.where(target_gene_id: mapped_genes.where(chromosome_accession: @params[:target_chromosome].to_s).select(:id))
      end
      total = scope.count
      # Curated links first, then inferred ones (co-expression; carried from
      # human by orthology), then binding only; each by publication support.
      ids = scope.order(Arel.sql("CASE gene_interactions.confidence WHEN 'low' THEN 2 WHEN 'inferred' THEN 1 ELSE 0 END, " \
                                 "COALESCE(cardinality(gene_interactions.pubmed_ids), 0) DESC, gene_interactions.id ASC"))
                 .offset(offset).limit(limit).pluck(:id)
      rows = GeneInteraction.where(id: ids)
                            .joins("INNER JOIN genes src ON src.id = gene_interactions.source_gene_id " \
                                   "INNER JOIN genes tgt ON tgt.id = gene_interactions.target_gene_id")
                            .pluck(
                              "gene_interactions.id", Arel.sql(EFFECT_SQL), "gene_interactions.confidence",
                              "gene_interactions.source_db", "gene_interactions.pubmed_ids", "gene_interactions.evidence",
                              "src.id", "src.gene_id", "src.symbol", "src.chromosome_accession", "src.start", "src.stop",
                              "tgt.id", "tgt.gene_id", "tgt.symbol", "tgt.chromosome_accession", "tgt.start", "tgt.stop"
                            ).sort_by { |row| ids.index(row[0]) }
      {
        genome_accession: @genome.accession_number,
        organism: { id: @genome.organism_id, species: @genome.species, common_name: @genome.common_name },
        filters: { confidence: confidence, interaction_type: types, source_db: sources, limit: limit,
                   offset: offset, gene: gene, direction: direction, chromosome: chromosome, min_publications: publications },
        total: total, returned: rows.size, offset: offset, has_more: offset + rows.size < total,
        dataset: dataset(all, mapped),
        interactions: rows.map { |r| serialize(r) }
      }
    end

    private

    # Coverage figures don't depend on the filters, and each is a pass over
    # every link. An import touches the genome, which renews them; the expiry
    # covers gene refreshes that move loci without one.
    def dataset(all, mapped)
      Rails.cache.fetch([ "regulation-dataset", @genome.id, @genome.updated_at&.to_f ], expires_in: 1.hour) do
        mapped_count = mapped.count
        { source_counts: all.group(:source_db).count, mapped_count: mapped_count,
          excluded_count: all.count - mapped_count, updated_at: all.maximum(:updated_at) }
      end
    end

    def either_endpoint(scope, genes)
      table = GeneInteraction.arel_table
      scope.where(table[:source_gene_id].in(genes.arel).or(table[:target_gene_id].in(genes.arel)))
    end

    def csv(key, default, allowed)
      values = @params[key].present? ? @params[key].to_s.split(",").map(&:strip) : default
      raise ArgumentError, "Invalid #{key}" unless (values - allowed).empty?
      values
    end

    def integer(key, default, min, max)
      return default if @params[key].blank?
      Integer(@params[key].to_s, 10).clamp(min, max)
    rescue ArgumentError
      raise ArgumentError, "Invalid #{key}"
    end

    def serialize(row)
      { id: row[0], type: row[1], confidence: row[2], source_db: row[3], pubmed_ids: Array(row[4]),
        evidence: row[5], source: endpoint(row[6, 6]), target: endpoint(row[12, 6]) }
    end

    def endpoint(row)
      %i[id ncbi_id symbol chromosome start stop].zip(row).to_h
    end
  end
end
