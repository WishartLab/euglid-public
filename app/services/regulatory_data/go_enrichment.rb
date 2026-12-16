require "open3"

module RegulatoryData
  # GO biological processes shared by each factor's targets in one genome.
  # Rails writes the inputs (every mapped gene's biological-process GO IDs;
  # every factor -> target link, by NCBI Gene ID) and
  # bioservice/scripts/regulon_go_enrichment.py runs goatools on them with
  # the Python GO_ENRICHMENT_PYTHON names (goatools lives in its own
  # environment, apart from the bioservice's). The script's significant terms
  # replace the genome's rows. A failed run raises and leaves the old rows.
  class GoEnrichment
    SCRIPT = Rails.root.join("bioservice/scripts/regulon_go_enrichment.py")
    Stats = Struct.new(:annotated_genes, :links, :factors, :terms, keyword_init: true)

    def initialize(genome:, obo:, python: ENV.fetch("GO_ENRICHMENT_PYTHON", nil), threads: 1)
      @genome = genome
      @obo = obo.to_s
      @python = python
      @threads = Integer(threads)
    end

    def run!
      raise ArgumentError, "Set GO_ENRICHMENT_PYTHON to a Python with goatools" if @python.blank?
      raise ArgumentError, "GO ontology not found: #{@obo}" unless File.file?(@obo)

      Dir.mktmpdir("regulon-go") do |dir|
        associations, links = File.join(dir, "associations.tsv"), File.join(dir, "regulons.tsv")
        out = File.join(dir, "terms.tsv")
        annotated = write_associations(associations)
        link_count = write_regulons(links)
        _stdout, err, status = Open3.capture3(@python, SCRIPT.to_s, "--associations", associations, "--regulons", links,
                                              "--obo", @obo, "--out", out, "--threads", @threads.to_s)
        raise "GO enrichment failed for #{@genome.accession_number}: #{err.lines.last(3).join.strip}" unless status.success?

        rows = import(out)
        Stats.new(annotated_genes: annotated, links: link_count, factors: rows.map { |r| r[:ncbi_gene_id] }.uniq.size, terms: rows.size)
      end
    end

    private

    def mapped_genes
      contigs = @genome.chromosomes.where(role: [ nil, "assembled-molecule" ])
      @genome.genes.where(chromosome_accession: contigs.select(:chr_accession)).where.not(gene_id: nil)
    end

    # Gene ID, then its biological-process GO IDs. Stored terms are
    # { "id" => "GO:..." } (older rows may hold the bare ID).
    def write_associations(path)
      count = 0
      File.open(path, "w") do |file|
        mapped_genes.pluck(:gene_id, :go_biological_processes).group_by(&:first).each do |gene_id, rows|
          ids = rows.flat_map { |_, terms| Array(terms) }.filter_map { |t| t.is_a?(Hash) ? t["id"] : t }
                    .select { |id| id.to_s.start_with?("GO:") }.uniq
          next if ids.empty?

          file.puts("#{gene_id}\t#{ids.join(';')}")
          count += 1
        end
      end
      count
    end

    def write_regulons(path)
      pairs = GeneInteraction.where(genome_id: @genome.id)
                             .joins("INNER JOIN genes src ON src.id = gene_interactions.source_gene_id " \
                                    "INNER JOIN genes tgt ON tgt.id = gene_interactions.target_gene_id")
                             .where.not(src: { gene_id: nil }).where.not(tgt: { gene_id: nil })
                             .distinct.pluck("src.gene_id", "tgt.gene_id")
      File.write(path, pairs.map { |s, t| "#{s}\t#{t}\n" }.join)
      pairs.size
    end

    def import(path)
      now = Time.current
      rows = File.readlines(path, chomp: true).reject(&:empty?).map do |line|
        factor, go_id, name, k, n, big_k, big_n, fold, p = line.split("\t")
        { genome_id: @genome.id, ncbi_gene_id: Integer(factor), go_id: go_id, name: name,
          targets_with_term: Integer(k), targets_tested: Integer(n), genes_with_term: Integer(big_k), genes_tested: Integer(big_n),
          fold: Float(fold), p_adjusted: Float(p), created_at: now, updated_at: now }
      end
      RegulatoryGoTerm.transaction do
        RegulatoryGoTerm.where(genome_id: @genome.id).delete_all
        rows.each_slice(5_000) { |slice| RegulatoryGoTerm.insert_all(slice) }
      end
      rows
    end
  end
end
