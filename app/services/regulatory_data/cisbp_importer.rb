require "zip"

module RegulatoryData
  # CIS-BP 3.10 (Weirauch et al. 2014, cisbp.ccbr.utoronto.ca) for one
  # genome: every transcription factor CIS-BP lists for the species, with its
  # DNA-binding-domain family, and motifs for the factors JASPAR has none for.
  # `regulatory:ingest_sources` keeps one species archive per organism key
  # (`cisbp/<key>.zip`: TF_Information.txt and pwms_all_motifs/).
  #
  # CIS-BP names factors, not genes. A factor is this genome's gene whose
  # symbol or locus tag is the factor's name, when exactly one gene has it.
  # A motif is "direct" when it was measured for the factor itself and
  # "inferred" when CIS-BP carries it over from a factor whose DNA-binding
  # domain is similar enough; up to MOTIFS per factor, direct first, as
  # probability matrices. Runs after MotifImporter (which replaces the
  # genome's motifs, CIS-BP's included) and replaces the genome's families.
  class CisbpImporter
    SOURCE_DB = "cisbp".freeze
    MOTIFS = 2
    STATUS = { "D" => "direct", "I" => "inferred", "N" => "none" }.freeze
    RANK = { "D" => 0, "I" => 1, "N" => 2 }.freeze
    MATCHED_BY = { "D" => "CIS-BP direct", "I" => "CIS-BP inferred" }.freeze

    Stats = Struct.new(:factors, :families, :motifs, :direct, :inferred, keyword_init: true)

    def initialize(genome:, archive_path:, locus_prefix: nil)
      @genome = genome
      @archive_path = archive_path.to_s
      @locus_prefix = locus_prefix.to_s
    end

    def run!
      raise ArgumentError, "CIS-BP archive not found: #{@archive_path}" unless File.file?(@archive_path)

      families = {}
      motifs = []
      factors = 0
      Zip::File.open(@archive_path) do |zip|
        info = zip.find_entry("TF_Information.txt") or raise "CIS-BP archive has no TF_Information.txt: #{@archive_path}"
        by_factor = parse_information(info.get_input_stream.read)
        factors = by_factor.size
        genes = gene_lookup
        with_jaspar = RegulatoryMotif.where(genome_id: @genome.id).where.not(matched_by: MATCHED_BY.values)
                                     .distinct.pluck(:ncbi_gene_id).to_set

        by_factor.each do |name, rows|
          ncbi = genes[name.downcase] || genes["#{@locus_prefix}#{name}".downcase]
          next if ncbi.nil? || families.key?(ncbi)

          best = rows.min_by { |r| RANK.fetch(r["TF_Status"], 9) }
          families[ncbi] = { ncbi_gene_id: ncbi, name: name, family: best["Family_Name"], dbds: best["DBDs"].presence,
                             motif_status: STATUS.fetch(best["TF_Status"], "none"), source_id: best["TF_ID"], source_db: SOURCE_DB }
          motifs.concat(motif_rows(zip, ncbi, name, rows)) unless with_jaspar.include?(ncbi)
        end
      end

      now = Time.current
      stamp = ->(row) { row.merge(genome_id: @genome.id, created_at: now, updated_at: now) }
      RegulatoryFactorFamily.transaction do
        RegulatoryFactorFamily.where(genome_id: @genome.id).delete_all
        RegulatoryMotif.where(genome_id: @genome.id, matched_by: MATCHED_BY.values).delete_all
        families.values.map(&stamp).each_slice(2_000) { |slice| RegulatoryFactorFamily.insert_all(slice) }
        motifs.map(&stamp).each_slice(2_000) { |slice| RegulatoryMotif.insert_all(slice) }
      end
      Stats.new(factors: factors, families: families.size, motifs: motifs.size,
                direct: motifs.count { |m| m[:matched_by] == MATCHED_BY["D"] },
                inferred: motifs.count { |m| m[:matched_by] == MATCHED_BY["I"] })
    end

    private

    # TF_Information.txt: one row per factor and motif, or one row with
    # Motif_ID "." for a factor without any. Grouped by factor name.
    def parse_information(text)
      lines = text.dup.force_encoding(Encoding::UTF_8).scrub("").each_line.map { |l| l.chomp.split("\t", -1) }
      header = lines.shift or return {}
      %w[TF_ID TF_Name TF_Status Family_Name Motif_ID].each do |column|
        raise "CIS-BP TF_Information.txt lacks #{column}" unless header.include?(column)
      end
      lines.map { |cells| header.zip(cells).to_h }
           .reject { |r| r["TF_Name"].blank? || r["Family_Name"].blank? }
           .group_by { |r| r["TF_Name"] }
    end

    def motif_rows(zip, ncbi, name, rows)
      rows.select { |r| MATCHED_BY.key?(r["TF_Status"]) && r["Motif_ID"].to_s.match?(/\AM\d/) }
          .uniq { |r| r["Motif_ID"] }
          .sort_by { |r| [ RANK.fetch(r["TF_Status"]), r["Motif_ID"] ] }
          .lazy.filter_map do |r|
            pfm = read_pwm(zip, r["Motif_ID"])
            next unless pfm

            { ncbi_gene_id: ncbi, matrix_id: r["Motif_ID"], name: name, tf_class: nil, tf_family: r["Family_Name"],
              matrix_taxon_ids: [], matched_by: MATCHED_BY.fetch(r["TF_Status"]), pfm: pfm }
          end.first(MOTIFS)
    end

    # pwms_all_motifs/<Motif_ID>.txt: "Pos A C G T", then one row of
    # probabilities per position. Licensed (TRANSFAC) motifs come empty.
    def read_pwm(zip, motif_id)
      entry = zip.find_entry("pwms_all_motifs/#{motif_id}.txt") or return nil
      rows = entry.get_input_stream.read.each_line.map { |l| l.split("\t").map(&:strip) }
      bases = rows.shift.to_a.drop(1)
      return nil unless bases == %w[A C G T] && rows.any?

      bases.each_with_index.to_h { |base, i| [ base, rows.map { |r| Float(r[i + 1], exception: false) || 0.0 } ] }
    end

    # Unique symbol, then locus tag => NCBI Gene ID; a name several genes share
    # is left out rather than guessed.
    def gene_lookup
      rows = @genome.genes.where.not(gene_id: nil).pluck(:gene_id, :symbol, :locus_tag)
      [ 1, 2 ].each_with_object({}) do |column, index|
        rows.group_by { |r| r[column].to_s.downcase }.each do |key, matches|
          ids = matches.map(&:first).uniq
          index[key] ||= ids.first if key.present? && ids.one?
        end
      end
    end
  end
end
