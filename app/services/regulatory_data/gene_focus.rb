module RegulatoryData
  # One gene's regulators and targets, one entry per partner and direction,
  # with every source's records for the pair combined: the best tier, the
  # sources, the publications, and the effect the signed records agree on
  # ("binds" when none is signed, or when they disagree, flagged `mixed`).
  # Ranked curated first, then inferred, then binding only; then by how many
  # sources and publications support the pair. Counts cover every partner;
  # `limit` caps each list.
  #
  # `factor` describes the gene as a transcription factor: its motifs (JASPAR's
  # first, then CIS-BP's for a factor JASPAR has none for), its family (JASPAR's,
  # else CIS-BP's DNA-binding-domain family) and how many binding sites TFLink
  # places for it. Each partner carries its family the same way. `binding_sites` lists the gene's
  # own sites (up to SITES) and every factor's sites within NEAR bp of it,
  # each marked when that factor is one of the gene's listed regulators.
  class GeneFocus
    TIER_RANK = { "high" => 0, "medium" => 1, "inferred" => 2, "low" => 3 }.freeze
    SITES = 2_000
    NEAR = 25_000
    NETWORK = 30
    GENE_COLUMNS = %i[id gene_id symbol chromosome_accession start stop].freeze
    # The genome's own JASPAR matrices, then a related species', then CIS-BP's
    # measured motifs, then those CIS-BP infers from a similar binding domain.
    MOTIF_ORDER = Arel.sql("CASE matched_by WHEN 'species' THEN 0 WHEN 'taxon group' THEN 1 " \
                           "WHEN 'CIS-BP direct' THEN 2 ELSE 3 END")

    class NotFound < StandardError; end

    def initialize(genome, params)
      @genome = genome
      @query = params[:gene].to_s.strip.first(100)
      @limit = params[:limit].present? ? Integer(params[:limit].to_s, 10).clamp(1, 2000) : 300
    rescue ArgumentError
      raise ArgumentError, "Invalid limit"
    end

    def call
      raise ArgumentError, "gene is required" if @query.blank?

      gene = find_gene
      rows = GeneInteraction.where(genome_id: @genome.id)
                            .where("source_gene_id = :g OR target_gene_id = :g", g: gene[:id])
                            .where(source_gene_id: mapped_genes.select(:id), target_gene_id: mapped_genes.select(:id))
                            .pluck(:id, :source_gene_id, :target_gene_id, :interaction_type, :confidence, :source_db, :pubmed_ids)
      partners = genes_by_id(rows.flat_map { |r| [ r[1], r[2] ] }.uniq - [ gene[:id] ])
      pairs = rows.group_by { |r| r[1] == gene[:id] ? [ :target, r[2] ] : [ :regulator, r[1] ] }
                  .map { |(role, partner_id), records| pair(role, partners.fetch(partner_id), records) }
                  .sort_by { |p| [ TIER_RANK.fetch(p[:tier], 9), -p[:sources].size, -p[:publications], p[:partner][:symbol].to_s ] }
      regulators, targets = pairs.partition { |p| p[:role] == :regulator }
      families = families_for(pairs.map { |p| p[:partner][:ncbi_id] })
      pairs.each { |p| p[:partner][:family] = families[p[:partner][:ncbi_id]] }
      {
        genome_accession: @genome.accession_number,
        gene: gene,
        factor: factor(gene),
        binding_sites: binding_sites(gene, regulators),
        network: network(gene, pairs.first(NETWORK)),
        go_terms: go_terms(gene),
        counts: { regulators: counts(regulators), targets: counts(targets) },
        regulators: regulators.first(@limit),
        targets: targets.first(@limit),
        limit: @limit
      }
    end

    private

    # Loci on the assembled chromosomes the map draws, as the Explorer has it.
    def mapped_genes
      contigs = @genome.chromosomes.where(role: [ nil, "assembled-molecule" ])
      Gene.where(chromosome_accession: contigs.select(:chr_accession)).where("genes.start > 0 AND genes.stop >= genes.start")
    end

    # Exact NCBI Gene ID or symbol (case-insensitive). A symbol shared by
    # several loci resolves to the one with the most regulatory records.
    def find_gene
      scope = mapped_genes.where(genome_id: @genome.id)
      candidates = if @query.match?(/\A\d{1,18}\z/)
        scope.where(gene_id: @query.to_i)
      else
        scope.where("LOWER(genes.symbol) = ?", @query.downcase)
      end
      found = candidates.limit(20).pluck(*GENE_COLUMNS)
      raise NotFound, "No mapped gene #{@query} in #{@genome.accession_number}" if found.empty?

      if found.size > 1
        ids = found.map(&:first)
        degree = GeneInteraction.where(genome_id: @genome.id).where("source_gene_id IN (:ids) OR target_gene_id IN (:ids)", ids: ids)
                                .pluck(:source_gene_id, :target_gene_id).flatten.tally
        found = [ found.max_by { |row| degree.fetch(row[0], 0) } ]
      end
      endpoint(found.first)
    end

    def factor(gene)
      motifs = RegulatoryMotif.where(genome_id: @genome.id, ncbi_gene_id: gene[:ncbi_id])
                              .order(MOTIF_ORDER, :matrix_id).limit(4)
                              .map { |m| m.slice(:matrix_id, :name, :tf_class, :tf_family, :matched_by, :matrix_taxon_ids, :pfm) }
      sites = RegulatoryBindingSite.where(genome_id: @genome.id, ncbi_gene_id: gene[:ncbi_id]).count
      cisbp = RegulatoryFactorFamily.find_by(genome_id: @genome.id, ncbi_gene_id: gene[:ncbi_id])
      top = motifs.first
      family = top&.dig("tf_family")
      source = top && (top["matched_by"].to_s.start_with?("CIS-BP") ? "CIS-BP" : "JASPAR")
      family, source = cisbp.family, "CIS-BP" if family.blank? && cisbp
      { family: family, family_source: family && source, tf_class: top&.dig("tf_class"), motifs: motifs, binding_sites: sites }
    end

    # The gene and its NETWORK best-supported partners, with every link among
    # them (partners that regulate each other: feed-forward loops, shared
    # regulators), one edge per ordered pair with its sources combined.
    def network(gene, pairs)
      nodes = ([ gene[:id] ] + pairs.map { |p| p[:partner][:id] }).uniq
      rows = GeneInteraction.where(genome_id: @genome.id, source_gene_id: nodes, target_gene_id: nodes)
                            .pluck(:source_gene_id, :target_gene_id, :interaction_type, :confidence, :source_db)
      edges = rows.group_by { |r| r[0, 2] }.map do |(source, target), records|
        signs = records.map { |r| r[2] }.reject { |t| t == "binds" }.uniq
        { source: source, target: target, effect: signs.one? ? signs.first : "binds", mixed: signs.size > 1,
          tier: records.map { |r| r[3] }.min_by { |t| TIER_RANK.fetch(t, 9) }, sources: records.map { |r| r[4] }.uniq.sort }
      end
      { nodes: nodes, edges: edges, limit: NETWORK }
    end

    # GO processes the gene's targets share, strongest first (regulatory:go_terms).
    def go_terms(gene)
      RegulatoryGoTerm.where(genome_id: @genome.id, ncbi_gene_id: gene[:ncbi_id]).order(:p_adjusted, :go_id).limit(10)
                      .map { |t| t.slice(:go_id, :name, :targets_with_term, :targets_tested, :genes_with_term, :genes_tested, :fold, :p_adjusted) }
    end

    def families_for(ncbi_ids)
      ids = ncbi_ids.compact.uniq
      families = RegulatoryMotif.where(genome_id: @genome.id, ncbi_gene_id: ids).order(MOTIF_ORDER, :matrix_id)
                                .pluck(:ncbi_gene_id, :tf_family).each_with_object({}) { |(id, family), map| map[id] ||= family }
      RegulatoryFactorFamily.where(genome_id: @genome.id, ncbi_gene_id: ids - families.keys)
                            .pluck(:ncbi_gene_id, :family).each { |id, family| families[id] ||= family }
      families
    end

    # The gene's own sites, and every factor's sites near it, as
    # { factor:, ncbi_gene_id:, chromosome:, start:, stop:, strand:, method:, regulator: }.
    def binding_sites(gene, regulators)
      symbols = Gene.where(genome_id: @genome.id).where.not(gene_id: nil)
      listed = regulators.map { |p| p[:partner][:ncbi_id] }.to_set
      columns = %i[ncbi_gene_id chromosome_accession start stop strand method]
      own = RegulatoryBindingSite.where(genome_id: @genome.id, ncbi_gene_id: gene[:ncbi_id]).order(:chromosome_accession, :start)
                                 .limit(SITES).pluck(*columns)
      near = RegulatoryBindingSite.where(genome_id: @genome.id, chromosome_accession: gene[:chromosome])
                                  .where("start <= ? AND stop >= ?", gene[:stop] + NEAR, gene[:start] - NEAR)
                                  .where.not(ncbi_gene_id: gene[:ncbi_id]).order(:start).limit(SITES).pluck(*columns)
      names = symbols.where(gene_id: (own + near).map(&:first).uniq).pluck(:gene_id, :symbol).to_h
      site = lambda do |(ncbi, chromosome, start, stop, strand, method)|
        { factor: names[ncbi], ncbi_gene_id: ncbi, chromosome: chromosome, start: start, stop: stop, strand: strand,
          method: method, regulator: listed.include?(ncbi) }
      end
      { own: own.map(&site), near: near.map(&site), near_bp: NEAR }
    end

    def genes_by_id(ids)
      Gene.where(id: ids).pluck(*GENE_COLUMNS).to_h { |row| [ row[0], endpoint(row) ] }
    end

    def endpoint(row)
      id, ncbi, symbol, chromosome, start, stop = row
      { id: id, ncbi_id: ncbi, symbol: symbol, chromosome: chromosome, start: start, stop: stop }
    end

    def pair(role, partner, records)
      signs = records.map { |r| r[3] }.reject { |t| t == "binds" }.uniq
      {
        role: role,
        partner: partner,
        effect: signs.one? ? signs.first : "binds",
        mixed: signs.size > 1,
        tier: records.map { |r| r[4] }.min_by { |t| TIER_RANK.fetch(t, 9) },
        sources: records.map { |r| r[5] }.uniq.sort,
        publications: records.flat_map { |r| Array(r[6]) }.uniq.size,
        records: records.size
      }
    end

    def counts(pairs)
      { total: pairs.size,
        effects: pairs.group_by { |p| p[:effect] }.transform_values(&:size),
        tiers: pairs.group_by { |p| p[:tier] }.transform_values(&:size) }
    end
  end
end
