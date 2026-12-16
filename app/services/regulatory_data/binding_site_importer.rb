module RegulatoryData
  # TFLink's binding sites (GFF3, v1.0) for one genome: where each
  # transcription factor binds, as TFLink gathered them from JASPAR, REDfly
  # and ORegAnno. Chromosomes are UCSC names ("chr2L"), matched to the
  # genome's chromosomes by UCSC name or by name; the factor is matched by its
  # UniProt accession (the Note attribute) or its symbol (Name). Sites on
  # unknown chromosomes or of unknown factors are counted and skipped.
  # Replaces the genome's TFLink sites in one transaction.
  class BindingSiteImporter
    SOURCE_DB = "tflink".freeze
    Stats = Struct.new(:sites, :factors, :unknown_chromosome, :unknown_factor, keyword_init: true)

    def initialize(genome:, gff_paths:)
      @genome = genome
      @paths = Array(gff_paths)
    end

    def run!
      contigs = contig_lookup
      factors = factor_lookup
      stats = Stats.new(sites: 0, factors: 0, unknown_chromosome: 0, unknown_factor: 0)
      now = Time.current
      rows = []
      @paths.each do |path|
        File.foreach(path) do |line|
          next if line.start_with?("#") || line.strip.empty?

          chrom, source, _type, start, stop, _score, strand, _phase, attributes = line.chomp.split("\t", 9)
          contig = contigs[chrom.to_s.downcase] || contigs[chrom.to_s.downcase.delete_prefix("chr")]
          unless contig
            stats.unknown_chromosome += 1
            next
          end

          attrs = attributes.to_s.split(";").to_h { |kv| kv.split("=", 2).values_at(0, 1) }
          ncbi = factors[:uniprot][attrs["Note"].to_s.downcase] || factors[:symbol][attrs["Name"].to_s.downcase]
          unless ncbi
            stats.unknown_factor += 1
            next
          end

          rows << { genome_id: @genome.id, ncbi_gene_id: ncbi, chromosome_accession: contig,
                    start: Integer(start), stop: Integer(stop), strand: strand.presence_in(%w[+ -]),
                    source_db: SOURCE_DB, method: source.to_s.delete_prefix("TFLink_from_"),
                    external_id: attrs["ID"], created_at: now, updated_at: now }
        end
      end
      RegulatoryBindingSite.transaction do
        RegulatoryBindingSite.where(genome_id: @genome.id, source_db: SOURCE_DB).delete_all
        rows.each_slice(5_000) { |slice| RegulatoryBindingSite.insert_all(slice) }
      end
      stats.sites = rows.size
      stats.factors = rows.map { |r| r[:ncbi_gene_id] }.uniq.size
      stats
    end

    private

    def contig_lookup
      @genome.chromosomes.pluck(:chr_accession, :ucsc_name, :name).each_with_object({}) do |(accession, ucsc, name), map|
        [ ucsc, name ].compact.each { |key| map[key.downcase] ||= accession }
      end
    end

    def factor_lookup
      rows = @genome.genes.where.not(gene_id: nil).pluck(:gene_id, :symbol, :uniprot_accession)
      unique = lambda do |column|
        rows.group_by { |r| r[column].to_s.downcase }.each_with_object({}) do |(key, matches), index|
          ids = matches.map(&:first).uniq
          index[key] = ids.first if key.present? && ids.one?
        end
      end
      { symbol: unique.call(1), uniprot: unique.call(2) }
    end
  end
end
